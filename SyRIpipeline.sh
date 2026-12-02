# Script:      Pipeline for running SyRI and comparing its results with Strand-seq–detected misoriented regions
# Author:      Eric Gerardo González-Segovia
# Email:       eric.glz.seg@gmail.com

##################################################################################
#selecting the 17 sunflower chromosomes
##################################################################################

cut -f 1 HanXRQr2.0-SUNRISE-2.1.genome.fasta.fai | head -n 17 > XRQ17chr.txt

cut -f 1 HanHA89r1.0-20210811.genome.fasta.fai | head -n 17 > HanHA89chr.txt


samtools faidx HanXRQr2.0-SUNRISE-2.1.genome.fasta -r XRQ17chr.txt | sed -E '/^>/s/HanXRQChr0?([0-9]+)/Chr\1/' > XRQ17chr.fasta

samtools faidx HanHA89r1.0-20210811.genome.fasta -r HanHA89chr.txt | sed -E '/^>/s/HanHA89Chr0?([0-9]+)/Chr\1/' > HA8917chr.fasta


##################################################################################
#running minimap2 
##################################################################################

minimap2 -ax asm5 --eqx Ha412HOv2.0-20181130_17chr_newname.fasta XRQ17chr.fasta  > XRQ17_Ha41217.sam

minimap2 -ax asm5 --eqx Ha412HOv2.0-20181130_17chr_newname.fasta HA8917chr.fasta > HA8917_Ha41217.sam

##################################################################################
#running Syri
##################################################################################

source /home/egonza02/projects/rrg-rieseber-ac/egonza02/bin/SYRI/SYRY_VENV/bin/activate

syri -c XRQ17_Ha41217.sam -r Ha412HOv2.0-20181130_17chr_newname.fasta -q XRQ17chr.fasta -k -F S --prefix XRQ17_Ha41217_syri

syri -c HA8917_Ha41217.sam -r Ha412HOv2.0-20181130_17chr_newname.fasta -q HA8917chr.fasta -k -F S --prefix HA8917_Ha41217_syri

#creating bed files with the inverted regions detected by Syri
awk '$11=="INV" {print $1, $2, $3}' HA8917_Ha41217_syrisyri.out | sed 's/[[:space:]]\+/\t/g' > Inversions_Ha89.bed

awk '$11=="INV" {print $1, $2, $3}' XRQ17_Ha41217_syrisyri.out | sed 's/[[:space:]]\+/\t/g' > Inversions_XRQ17.bed

##################################################################################
#Rscript to compare Inversions detected with syri and the 88 misoriented regions
##################################################################################

library(GenomicRanges)
library(rtracklayer)

# ==========================================
# 1. Cargar los archivos BED (usando read.table por si tienen espacios)
# ==========================================

# Cargar gr1 ("88_misorients_v2.bed")
df1 <- read.table("88_misorients_v2.bed", header = FALSE, sep = "")
colnames(df1)[1:3] <- c("seqnames", "start", "end")
gr1 <- makeGRangesFromDataFrame(df1, keep.extra.columns = TRUE)

# Cargar gr2 ("Inversions_Ha89.bed")
df2 <- read.table("Inversions_Ha89.bed", header = FALSE, sep = "")
#df2 <- read.table("Inversions_XRQ17.bed", header = FALSE, sep = "")
colnames(df2)[1:3] <- c("seqnames", "start", "end")
gr2 <- makeGRangesFromDataFrame(df2, keep.extra.columns = TRUE)


# ==========================================
# 2. Encontrar sobrelapes y calcular cobertura
# ==========================================

hits <- findOverlaps(gr1, gr2)

q_hits <- queryHits(hits)
s_hits <- subjectHits(hits)

# Calcular la intersección exacta
inter <- pintersect(gr1[q_hits], gr2[s_hits])
overlap_width <- width(inter)

# Calcular el porcentaje de cobertura respecto a gr1
gr1_width <- width(gr1[q_hits])
fraction_coverage <- overlap_width / gr1_width


# ==========================================
# 3. Filtrar por al menos 80% de cobertura (>= 0.80)
# ==========================================

umbral <- 0.4
valid_indices <- which(fraction_coverage >= umbral)

# Filtrar los rangos correspondientes
gr1_filtrado <- gr1[q_hits[valid_indices]]
gr2_filtrado <- gr2[s_hits[valid_indices]]


# ==========================================
# 4. Construir la tabla final de resultados
# ==========================================

tabla_resultados <- data.frame(
  # Coordenadas de gr1 (Query)
  strandseq_chr   = as.character(seqnames(gr1_filtrado)),
  strandseq_start = start(gr1_filtrado),
  strandseq_end   = end(gr1_filtrado),

  # Coordenadas de gr2 (Subject / Match)
  Ha89_chr   = as.character(seqnames(gr2_filtrado)),
  Ha89_start = start(gr2_filtrado),
  Ha89_end   = end(gr2_filtrado),

  # Métricas
  overlap_bp  = overlap_width[valid_indices],
  frac_cov    = fraction_coverage[valid_indices]
)

# Mostrar un resumen en consola de las primeras filas
head(tabla_resultados)

# Exportar los resultados a un archivo CSV (o TSV)
write.table(tabla_resultados, file = "sobrelapes_strandseq88_vs_Ha89_40pct.txt", row.names = FALSE, quote = FALSE )
