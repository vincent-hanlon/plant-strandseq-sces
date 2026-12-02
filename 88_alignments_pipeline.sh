# Script:      Pipeline to select the sequences from Strand-seq–detected misoriented regions and compare them with XRQ and Ha89
# Author:      Eric Gerardo González-Segovia
# Email:       eric.glz.seg@gmail.com

##################################################################################
#Selecting the 88 fasta sequences
##################################################################################
for region in $(awk '{print $1":"$2"-"$3}' 88_misorients_v2.bed)
do

samtools faidx Ha412HOv2.0-20181130_17chr_newname.fasta $region >> 88_regions.fasta

done

##################################################################################
#Aligning the 88 fasta sequences to XRQ and Ha89
##################################################################################

 minimap2 -t 4 -cx asm10 HanXRQr2.0-SUNRISE-2.1.genome.fasta 88_regions.fasta > 88_vs_XRQ_asm10.paf

 minimap2 -t 4 -cx asm10 HanHA89r1.0-20210811.genome.fasta 88_regions.fasta > 88_vs_Ha89_asm10.paf

##################################################################################
#selecting the first 12 columns from the paf files and running Besthits_improved.R
##################################################################################

for i in $(ls *_asm10.paf)
do

cut -f 1-12 $i > 12_"$i".txt
Rscript Besthits_improved.R 12_"$i".txt

done

##################################################################################
# Besthits_improved.R
##################################################################################

#!/usr/bin/env Rscript
library(dplyr)
library(readr)

# ---------- PARÁMETROS ----------
# Uso: Rscript best_hits.R archivo_12col.paf
args     <- commandArgs(trailingOnly = TRUE)
paf_file <- if (length(args) >= 1) args[1] else "88_vs_XRQ_12col.paf"
prefix   <- sub("\\.paf$", "", basename(paf_file))

# Encadenado de fragmentos
MAX_GAP_QUERY_FRAC <- 0.3      # gap máximo en el query, como fracción de query_len
MAX_GAP_TARGET     <- 100000   # distancia máxima entre fragmentos en el destino (bp)
TOL                <- 200      # solapamiento tolerado en la query (bp)

# Selección
RATIO_MIN   <- 0.90    # "igual de bueno" = score >= 90% del mejor DE SU SEGMENTO
SEG_OVERLAP <- 0.5     # dos cadenas son del mismo segmento si se solapan >= 50% en la query
MIN_SEG_BP  <- 1000    # segmentos secundarios con menos bases alineadas no van al final

# ---------- 1. LEER ----------
paf <- read_tsv(paf_file,
  col_names = c("query_name", "query_len", "query_start", "query_end",
                "strand",
                "target_name", "target_len", "target_start", "target_end",
                "n_matches", "aln_len", "mapq"),
  col_types = "ciiicciiiiii")

# ---------- 2. ENCADENAR (sin importar el strand) ----------
chained <- paf %>%
  mutate(ident = 100 * n_matches / aln_len) %>%     # identidad de cada alineamiento
  group_by(query_name, target_name) %>%
  arrange(query_start, .by_group = TRUE) %>%
  mutate(
    max_gap_query = MAX_GAP_QUERY_FRAC * query_len,
    gap_query  = query_start - lag(query_end),       # hueco contra el alineamiento anterior
    gap_target = pmax(target_start - lag(target_end),
                      lag(target_start) - target_end, 0L),
    ok = !is.na(gap_query) &
         gap_query >= -TOL & gap_query <= max_gap_query &
         gap_target <= MAX_GAP_TARGET,
    chain_id = cumsum(!ok)                           # nueva cadena cuando ok es FALSE
  ) %>%
  ungroup()

# ---------- 3. UNA FILA POR CADENA ----------
chains <- chained %>%
  group_by(query_name, target_name, chain_id) %>%
  mutate(
    # bases NUEVAS de la query que aporta cada fragmento (no cuenta solapes dos veces)
    prev_end = lag(cummax(query_end), default = 0L),
    new_bp   = pmax(0L, query_end - pmax(query_start, prev_end))
  ) %>%
  summarise(
    # --- listas y cálculos por alineamiento (van primero, antes de sobrescribir columnas) ---
    segments_query  = paste0(query_start,  "-", query_end,  strand, collapse = ";"),
    segments_target = paste0(target_start, "-", target_end, strand, collapse = ";"),
    mapq_each       = paste(mapq, collapse = ";"),
    ident_each      = paste(round(ident, 2), collapse = ";"),
    strand_chain    = if (n_distinct(strand) == 1) first(strand) else "mixed",
    n_fragments     = n(),

    # --- % en la hebra negativa (sin contar gaps entre alineamientos) ---
    pct_minus_matches = 100 * sum(n_matches[strand == "-"]) / sum(n_matches),
    pct_minus_bp      = 100 * sum(new_bp[strand == "-"])    / sum(new_bp),

    # --- totales ---
    query_len         = first(query_len),
    query_aligned_len = sum(new_bp),
    n_matches         = sum(n_matches),
    aln_len_total     = sum(aln_len),
    mapq_max          = max(mapq),
    query_start       = min(query_start),
    query_end         = max(query_end),
    target_start      = min(target_start),
    target_end        = max(target_end),
    .groups = "drop"
  ) %>%
  mutate(
    query_span      = query_end - query_start,       # incluye gaps
    target_span     = target_end - target_start,     # incluye gaps
    gap_query_total = query_span - query_aligned_len,
    query_cov       = query_aligned_len / query_len,
    ident_no_gaps   = 100 * n_matches / aln_len_total,                 # sin gaps entre alineamientos
    ident_with_gaps = 100 * n_matches / pmax(query_span, target_span), # con gaps
    is_chained      = n_fragments > 1,
    score           = query_aligned_len * ident_no_gaps / 100
  )

# ---------- 4. SEGMENTOS DE LA QUERY Y RANKING ----------
# Agrupa las cadenas de una región por el tramo de la query que cubren:
# la mejor cadena abre el segmento 1 y se le unen las que se solapan con ella;
# con lo que queda se repite, hasta agotar las cadenas.
assign_segments <- function(df, min_overlap) {
  df  <- df %>% arrange(desc(score))
  seg <- rep(NA_integer_, nrow(df))
  s   <- 0L
  while (anyNA(seg)) {
    s <- s + 1L
    i <- which(is.na(seg))[1]                        # mejor cadena que queda
    ov <- pmax(0, pmin(df$query_end, df$query_end[i]) -
                  pmax(df$query_start, df$query_start[i]))
    frac <- ov / pmin(df$query_end - df$query_start,
                      df$query_end[i] - df$query_start[i])
    seg[is.na(seg) & frac >= min_overlap] <- s
  }
  df$segment_id <- seg
  df
}

segmented <- chains %>%
  group_by(query_name) %>%
  group_modify(~ assign_segments(.x, SEG_OVERLAP)) %>%
  ungroup()

ranked <- segmented %>%
  group_by(query_name, segment_id) %>%
  arrange(desc(score), .by_group = TRUE) %>%
  mutate(
    rank             = row_number(),
    ratio            = score / first(score),     # contra el mejor DE SU SEGMENTO
    segment_start    = first(query_start),       # tramo de la query del mejor de su segmento
    segment_end      = first(query_end),
    seg_best_aligned = first(query_aligned_len),
    mapq_best        = first(mapq_max),          # MAPQ del mejor hit (informativo)
    n_hits           = sum(ratio >= RATIO_MIN),  # copias igual de buenas en este segmento
    prob_repeat      = mapq_best == 0            # TRUE si el mejor del segmento tiene MAPQ 0
  ) %>%
  ungroup() %>%
  arrange(query_name, segment_id, rank)

# ---------- 5. SELECCIÓN Y SALIDA ----------
# Se conserva: el segmento 1 (el mejor de la región) siempre, y los demás
# segmentos solo si su mejor cadena alinea al menos MIN_SEG_BP.
final <- ranked %>%
  filter(ratio >= RATIO_MIN,
         segment_id == 1 | seg_best_aligned >= MIN_SEG_BP)

write_tsv(ranked, paste0(prefix, "_all_chains.tsv"))   # todas las cadenas
write_tsv(final,  paste0(prefix, "_best_hits.tsv"))    # selección final

message("Regiones en el PAF:            ", n_distinct(paf$query_name))
message("Regiones con al menos un hit:  ", n_distinct(final$query_name))


###############################################
#Selecting inversions
################################################
for i in $(ls *_best_hits.tsv)

do


awk 'NR==1 {print; next}
{
    match($1, /Chr[0-9]+/)
    chr1=substr($1,RSTART,RLENGTH)

    match($2, /Chr[0-9]+/)
    chr2=substr($2,RSTART,RLENGTH)

    sub(/^Chr0/, "Chr", chr1)
    sub(/^Chr0/, "Chr", chr2)

    if ($10 > 50 && $24 > 0.3 && $25 > 90 && $37 == "FALSE" && $16 > 0 && chr1 == chr2)
        print
}'  $i > INVERSIONS_"$i".final

done


