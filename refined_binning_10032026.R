# GLOBAL BINNING - all EXTREMOPHILES from Science Reports 2023
# Hyperthermophiles vs Thermophiles
# Hyperthermophiles vs Mesophiles
# Hyperthermophiles vs Psychrophiles
# Thermophiles vs Mesophiles
# Thermophiles vs Psychrophiles
# Mesophiles vs Psychrophiles
# Alcaliphiles vs Acidophiles
# Alcaliphiles vs Hyperthermophiles
# Alcaliphiles vs Thermophiles
# Alcaliphiles vs Mesophiles
# Alcaliphiles vs Psychrophiles
# Acidophiles vs Hyperthermophiles
# Acidophiles vs Thermophiles
# Acidophiles vs Mesophiles
# Acidophiles vs Psychrophiles 

# install.packages("ggpubr")

library(dplyr)
library(readr)

setwd('/home/dimitri/project4/Extremophiles')
getwd()


df <- read_tsv(
  "Extremophiles_GTDB.tsv",
  quote = "",
  comment = ""
)

archaea <- df[df$Domain=="Archaea",]

unique(archaea$pH )

# hyperthermophiles <- archaea[archaea$Temperature == "Hyperthermophiles", ]
# thermophiles <- archaea[archaea$Temperature == "Thermophiles", ]
# mesophiles <- archaea[archaea$Temperature == "Mesophiles", ]
# psychrophiles <- archaea[archaea$Temperature == "Psychrophiles", ]
# alcaliphiles <- archaea[archaea$pH == "Alcaliphiles", ] 
# acidophiles <- archaea[archaea$pH == "Acidophiles", ]

hyperthermophiles <- archaea %>% 
  filter(Temperature == "Hyperthermophiles")

thermophiles <- archaea %>% 
  filter(Temperature == "Thermophiles")

mesophiles <- archaea %>% 
  filter(Temperature == "Mesophiles")

psychrophiles <- archaea %>% 
  filter(Temperature == "Psychrophiles")

psychrophiles_short <- psychrophiles[ , c(1, 4, 14)]


alcaliphiles <- archaea %>% 
  filter(pH == "Alkaliphiles")

acidophiles <- archaea %>% 
  filter(pH == "Acidophiles")


x <- archaea$Assembly
# remove empty strings and the literal word "species"
clean <- x[x != ""]
cat(clean, sep = "\n")

#download all 250 archaea genomes based on their accession numbers from the original GTDB table

library(G4SNVHunter)
library(Biostrings)
library(GenomicRanges)

# set working directory to the parent containing genome folders
setwd('/home/dimitri/project4/Extremophiles/refined_binning/all_archaea_genomes')

root_dir <- "."

dirs <- list.dirs(root_dir, recursive = FALSE)

# helper to filter out plasmids
is_chromosome <- function(seqnames) {
  # 1. Specifically look for the word "plasmid"
  # 2. Look for lowercase 'p' followed by numbers (common for plasmids)
  # 3. IGNORE matches that look like NCBI Accessions (e.g., CP011393.1) 
  # by making the search Case Sensitive for the "p" prefix.
  
  is_plasmid <- grepl("plasmid|p[0-9]+", seqnames, ignore.case = FALSE) | 
    grepl("plasmid", seqnames, ignore.case = TRUE)
  
  return(!is_plasmid)
}

# run G4Hunter on chromosome sequences only
run_g4hunt_chr <- function(fasta_path, out_file, window=25, threshold=1.2) {
  
  # 1. Load the FASTA file
  # Use DNAStringSet to handle genomic data efficiently
  all_seqs <- Biostrings::readDNAStringSet(fasta_path)
  seq_names <- names(all_seqs)
  
  # 2. Filter for chromosomes only using your helper
  chr_idx <- which(is_chromosome(seq_names))
  
  if (length(chr_idx) == 0) {
    warning("No chromosome sequences detected in: ", fasta_path)
    return(NULL)
  }
  
  chr_seqs <- all_seqs[chr_idx]
  
  # 3. --- STARK CLEANING STEP ---
  # Convert to character to strip all Biostrings metadata/alphabet masks
  raw_strings <- as.character(chr_seqs)
  
  # Force to Uppercase and replace ANY character that isn't A, C, G, T, U, or N 
  # This handles IUPAC codes (R, Y, S, W, K, M, B, D, H, V) by converting to N
  clean_strings <- gsub("[^ACGTUN]", "N", toupper(raw_strings))
  
  # Reconstruct the DNAStringSet from the clean character vector
  # We re-apply the original names so the output file still has them
  clean_chr_seqs <- Biostrings::DNAStringSet(clean_strings)
  names(clean_chr_seqs) <- seq_names[chr_idx]
  
  # 4. Run G4Hunter
  # G4HunterDetect will now only see the 6 characters it allows
  message("  Analyzing ", length(clean_chr_seqs), " chromosome sequence(s)...")
  
  tryCatch({
    g4res <- G4HunterDetect(clean_chr_seqs,
                            window_size = window,
                            threshold = threshold)
    
    # 5. Export results
    exportG4(g4res, filename = out_file, include_metadata = TRUE)
    
  }, error = function(e) {
    message("  Error during G4Hunter processing for: ", fasta_path)
    message("  System error: ", e$message)
  })
}

for (d in dirs) {
  # find fasta
  fasta <- list.files(d, pattern="\\.fna$", full.names = TRUE)
  if (length(fasta) == 0) next
  
  base <- basename(d)
  outfile <- file.path(root_dir, paste0(base, "_chr_G4Hunter.csv"))
  
  message("Processing ", base)
  run_g4hunt_chr(fasta_path = fasta, out_file = outfile)
}


# Step 2 — compute genome features for ALL genomes

g4_files <- list.files(pattern="_chr_G4Hunter.csv")


g4_features <- map_df(g4_files, function(file){
  
  df <- read_csv(file)
  
  genome_name <- str_remove(file, "_chr_G4Hunter.csv")
  
  fasta_file <- list.files(genome_name, pattern="\\.fna$", full.names=TRUE)
  
  seqs <- readDNAStringSet(fasta_file)
  
  chr_idx <- which(is_chromosome(names(seqs)))
  chr_seqs <- seqs[chr_idx]
  
  genome_len <- sum(width(chr_seqs))
  gc_pct <- sum(letterFrequency(chr_seqs,"GC")) / genome_len * 100
  
  tibble(
    genome = genome_name,
    g4_count = nrow(df),
    g4_density = nrow(df)/(genome_len/1e6),
    GC_percent = gc_pct
  )
  
})

# Step 3 — add ecological metadata

dat <- left_join(g4_features, archaea, by=c("genome"="Assembly"))


# Step 4 — comparisons:

sub <- dat %>%
  filter(Temperature %in% c("Hyperthermophiles","Thermophiles"))

# ggplot(sub, aes(Temperature, g4_density)) +
#   geom_violin() +
#   geom_jitter(width=0.15)
# 
# ggplot(sub, aes(x=Temperature, y=g4_density, color=Temperature)) +
#   geom_violin(trim=FALSE) +
#   geom_point(position=position_jitter(width=0.15), size=2) +
#   stat_summary(fun = median, geom = "crossbar", width = 0.5, color = "black") +
#   labs(x="Temperature", y="G4 density (per Mb)")
# 
# ggplot(sub, aes(x=Temperature, y=g4_density, color=Temperature)) +
#   geom_violin(trim=FALSE) +
#   geom_point(position=position_jitter(width=0.15), size=2) +
#   stat_summary(fun = median, geom = "crossbar", width = 0.5, color = "black") +
#   geom_text_repel(aes(label = genome), size = 3) +
#   labs(x="Temperature", y="G4 density (per Mb)")


wilcox.test(g4_density ~ Temperature, data=sub)


# alternate plotting

# install.packages("ggsignif")
# install.packages("ggrepel")

library(ggplot2)
library(ggsignif)
library(ggrepel)

# ggplot(sub, aes(x = Temperature, y = g4_density, color = Temperature)) +
#   geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
#   geom_jitter(width = 0.15, size = 2) +
#   stat_summary(fun = median, geom = "crossbar", width = 0.5, color = "black") +
#   geom_signif(
#     comparisons = list(c("Hyperthermophiles","Thermophiles")),
#     test = "wilcox.test",
#     map_signif_level = TRUE
#   ) +
#   labs(x="Temperature", y="G4 density (per Mb)") +
#   theme_minimal()

# +++++++++++++++++++++++++++++++++


ggplot(sub, aes(x = Temperature, y = g4_density, fill = Temperature)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  # geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Hyperthermophiles","Thermophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Temperature group", y = "G4 density (per Mb)") +
  # annotate("text", x = Inf, y = Inf, label = "Temperature group", vjust = 2, hjust = 1, size = 5) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

# =============================================================
# =================Hyper vs Meso===============================
# =============================================================

sub <- dat %>%
  filter(Temperature %in% c("Hyperthermophiles","Mesophiles"))

ggplot(sub, aes(x = Temperature, y = g4_density, fill = Temperature)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  # geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Hyperthermophiles","Mesophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  # geom_text_repel(aes(label = genome), size = 3) +
  geom_text_repel(aes(label = Species), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Temperature group", y = "G4 density (per Mb)") +
  # annotate("text", x = Inf, y = Inf, label = "Temperature group", vjust = 2, hjust = 1, size = 5) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

# =============================================================
# =================Hyper vs Psychro============================
# =============================================================

unique(dat$Temperature)

sub <- dat %>%
  filter(Temperature %in% c("Hyperthermophiles","Psychrophiles"))

ggplot(sub, aes(x = Temperature, y = g4_density, fill = Temperature)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  # geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Hyperthermophiles","Psychrophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Temperature group", y = "G4 density (per Mb)") +
  # annotate("text", x = Inf, y = Inf, label = "Temperature group", vjust = 2, hjust = 1, size = 5) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )


# =============================================================
# =================Thermo vs Meso============================
# =============================================================

unique(dat$Temperature)

sub <- dat %>%
  filter(Temperature %in% c("Thermophiles","Mesophiles"))

ggplot(sub, aes(x = Temperature, y = g4_density, fill = Temperature)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  # geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Thermophiles","Mesophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  # geom_text_repel(aes(label = Species), size = 3) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Temperature group", y = "G4 density (per Mb)") +
  # annotate("text", x = Inf, y = Inf, label = "Temperature group", vjust = 2, hjust = 1, size = 5) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )


# =============================================================
# =================Thermo vs Psychro============================
# =============================================================

unique(dat$Temperature)

sub <- dat %>%
  filter(Temperature %in% c("Thermophiles","Psychrophiles"))

ggplot(sub, aes(x = Temperature, y = g4_density, fill = Temperature)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  # geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Thermophiles","Psychrophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Temperature group", y = "G4 density (per Mb)") +
  # annotate("text", x = Inf, y = Inf, label = "Temperature group", vjust = 2, hjust = 1, size = 5) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )


# =============================================================
# =================Meso vs Psychro============================
# =============================================================

unique(dat$Temperature)

sub <- dat %>%
  filter(Temperature %in% c("Mesophiles","Psychrophiles"))

ggplot(sub, aes(x = Temperature, y = g4_density, fill = Temperature)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  # geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Mesophiles","Psychrophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Temperature group", y = "G4 density (per Mb)") +
  # annotate("text", x = Inf, y = Inf, label = "Temperature group", vjust = 2, hjust = 1, size = 5) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

# =============================================================
# =================Alkali vs Acido============================
# =============================================================

unique(dat$Temperature)
unique(dat$pH)

sub <- dat %>%
  filter(pH %in% c("Alkaliphiles","Acidophiles"))

ggplot(sub, aes(x = pH, y = g4_density, fill = pH)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  # geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Alkaliphiles","Acidophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "pH group", y = "G4 density (per Mb)") +
  # annotate("text", x = Inf, y = Inf, label = "Temperature group", vjust = 2, hjust = 1, size = 5) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ pH, data=sub)

# =============================================================
# =================Alkali vs Hyper============================
# =============================================================

sub <- dat %>%
  mutate(group = case_when(
    pH == "Alkaliphiles" & Temperature == "Hyperthermophiles" ~ NA_character_,  # exclude overlap
    pH == "Alkaliphiles" ~ "Alkaliphiles",
    Temperature == "Hyperthermophiles" ~ "Hyperthermophiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))


ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Alkaliphiles","Hyperthermophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "pH vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)

# =============================================================
# =================Alkali vs Thermo============================
# =============================================================

unique(dat$Temperature)
unique(dat$pH)

sub <- dat %>%
  mutate(group = case_when(
    pH == "Alkaliphiles" & Temperature == "Thermophiles" ~ NA_character_,  # exclude overlap
    pH == "Alkaliphiles" ~ "Alkaliphiles",
    Temperature == "Thermophiles" ~ "Thermophiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))


ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Alkaliphiles","Thermophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "pH vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)

# =============================================================
# =================Alkali vs Meso============================
# =============================================================

unique(dat$Temperature)
unique(dat$pH)

sub <- dat %>%
  mutate(group = case_when(
    pH == "Alkaliphiles" & Temperature == "Mesophiles" ~ NA_character_,  # exclude overlap
    pH == "Alkaliphiles" ~ "Alkaliphiles",
    Temperature == "Mesophiles" ~ "Mesophiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))


ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Alkaliphiles","Mesophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "pH vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)

# =============================================================
# =================Alkali vs Psychro============================
# =============================================================

unique(dat$Temperature)
unique(dat$pH)

sub <- dat %>%
  mutate(group = case_when(
    pH == "Alkaliphiles" & Temperature == "Psychrophiles" ~ NA_character_,  # exclude overlap
    pH == "Alkaliphiles" ~ "Alkaliphiles",
    Temperature == "Psychrophiles" ~ "Psychrophiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))


ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Alkaliphiles","Psychrophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "pH vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)

# =============================================================
# =================Acido vs Meso============================
# =============================================================

unique(dat$Temperature)
unique(dat$pH)

sub <- dat %>%
  mutate(group = case_when(
    pH == "Acidophiles" & Temperature == "Mesophiles" ~ NA_character_,  # exclude overlap
    pH == "Acidophiles" ~ "Acidophiles",
    Temperature == "Mesophiles" ~ "Mesophiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))


ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Acidophiles","Mesophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "pH vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)

# =============================================================
# =================Acido vs Psychro============================
# =============================================================

unique(dat$Temperature)
unique(dat$pH)

sub <- dat %>%
  mutate(group = case_when(
    pH == "Acidophiles" & Temperature == "Psychrophiles" ~ NA_character_,  # exclude overlap
    pH == "Acidophiles" ~ "Acidophiles",
    Temperature == "Psychrophiles" ~ "Psychrophiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))


ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Acidophiles","Psychrophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "pH vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)

# =============================================================
# =================HALOPHILES vs Hyper=======================
# =============================================================

unique(dat$Temperature)
unique(dat$pH)

halophiles <- archaea$Phylum == "Halobacteriota" &
  archaea$Class %in% c("Halobacteria","Haloarchaea")

sub <- dat %>%
  mutate(group = case_when(
    halophiles & Temperature == "Hyperthermophiles" ~ NA_character_,  # exclude overlap
    halophiles ~ "Halophiles",
    Temperature == "Hyperthermophiles" ~ "Hyperthermophiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))

table(sub$group)

# x <- sub[sub$group == "Halophiles",]
# y <- sub[sub$group == "Hyperthermophiles",]

ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Halophiles","Hyperthermophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Salinity vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)

# =============================================================
# =================HALOPHILES vs Thermo=======================
# =============================================================

unique(dat$Temperature)
unique(dat$pH)

halophiles <- archaea$Phylum == "Halobacteriota" &
  archaea$Class %in% c("Halobacteria","Haloarchaea")

sub <- dat %>%
  mutate(group = case_when(
    halophiles & Temperature == "Thermophiles" ~ NA_character_,  # exclude overlap
    halophiles ~ "Halophiles",
    Temperature == "Thermophiles" ~ "Thermophiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))

table(sub$group)

# x <- sub[sub$group == "Halophiles",]
# y <- sub[sub$group == "Hyperthermophiles",]

ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Halophiles","Thermophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Salinity vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)

# =============================================================
# =================HALOPHILES vs Meso =======================
# =============================================================

unique(dat$Temperature)
unique(dat$pH)

halophiles <- archaea$Phylum == "Halobacteriota" &
  archaea$Class %in% c("Halobacteria","Haloarchaea")

sub <- dat %>%
  mutate(group = case_when(
    halophiles & Temperature == "Mesophiles" ~ NA_character_,  # exclude overlap
    halophiles ~ "Halophiles",
    Temperature == "Mesophiles" ~ "Mesophiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))

table(sub$group)

# x <- sub[sub$group == "Halophiles",]
# y <- sub[sub$group == "Hyperthermophiles",]

ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Halophiles","Mesophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Salinity vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)

# =============================================================
# =================HALOPHILES vs Psychro =======================
# =============================================================

unique(dat$Temperature)
unique(dat$pH)

halophiles <- archaea$Phylum == "Halobacteriota" &
  archaea$Class %in% c("Halobacteria","Haloarchaea")

unique(archaea$Class)

sub <- dat %>%
  mutate(group = case_when(
    halophiles & Temperature == "Psychrophiles" ~ NA_character_,  # exclude overlap
    halophiles ~ "Halophiles",
    Temperature == "Psychrophiles" ~ "Psychrophiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))

table(sub$group)

# x <- sub[sub$group == "Halophiles",]
# y <- sub[sub$group == "Hyperthermophiles",]

ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Halophiles","Psychrophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Salinity vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)

# =============================================================
# =================HALOPHILES vs Alkali =======================
# =============================================================

unique(dat$pH)

halophiles <- archaea$Phylum == "Halobacteriota" &
  archaea$Class %in% c("Halobacteria","Haloarchaea")

sub <- dat %>%
  mutate(group = case_when(
    halophiles & pH == "Alkaliphiles" ~ NA_character_,  # exclude overlap
    halophiles ~ "Halophiles",
    pH == "Alkaliphiles" ~ "Alkaliphiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))

table(sub$group)

# x <- sub[sub$group == "Halophiles",]
# y <- sub[sub$group == "Hyperthermophiles",]

ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Halophiles","Alkaliphiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Salinity vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)

# =============================================================
# =================HALOPHILES vs Acido  =======================
# =============================================================

unique(dat$pH)

halophiles <- archaea$Phylum == "Halobacteriota" &
  archaea$Class %in% c("Halobacteria","Haloarchaea")

sub <- dat %>%
  mutate(group = case_when(
    halophiles & pH == "Acidophiles" ~ NA_character_,  # exclude overlap
    halophiles ~ "Halophiles",
    pH == "Acidophiles" ~ "Acidophiles",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))

table(sub$group)

# x <- sub[sub$group == "Halophiles",]
# y <- sub[sub$group == "Hyperthermophiles",]

ggplot(sub, aes(x = group, y = g4_density, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_jitter(width = 0.12, size = 2, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1, color = "black") +
  geom_signif(
    comparisons = list(c("Halophiles","Acidophiles")),
    test = "wilcox.test",
    map_signif_level = TRUE,
    textsize = 6
  ) +
  geom_text_repel(aes(label = genome), size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05,0.15))) +
  labs(x = "Salinity vs T° group", y = "G4 density (per Mb)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face="bold"),
    panel.grid.minor = element_blank()
  )

wilcox.test(g4_density ~ group, data = sub)







library(ggpubr)

# ggplot(dat, aes(x = Temperature, y = g4_density, color = Temperature)) +
#   geom_violin(trim = FALSE) +
#   geom_jitter(width = 0.15, size = 3) +
#   stat_summary(fun = median, geom = "crossbar", width = 0.5, color = "black") +
#   stat_compare_means(method = "wilcox.test", label = "p.signif") +
#   labs(x="Temperature", y="G4 density (per Mb)") +
#   theme_minimal()

comparisons <- list(
  c("Hyperthermophiles","Thermophiles"),
  c("Hyperthermophiles","Mesophiles"),
  c("Hyperthermophiles","Psychrophiles"),
  c("Psychrophiles", "Mesophiles")
)

ggplot(dat, aes(Temperature, g4_density, color = Temperature)) +
  geom_violin(trim=FALSE) +
  geom_jitter(width=0.15, size=3) +
  stat_summary(fun=median, geom="crossbar", width=0.5) +
  stat_compare_means(
    comparisons = comparisons,
    method = "wilcox.test",
    label = "p.signif"
  ) +
  theme_minimal()


#$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
#$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
#$$$$$$$$$$$$$$$$ GC% vs G4 density $$$$$$$$$$$$$$$$$$$$$$$$$$ - TEMPERATURE!!!
#$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
#$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$

# assuming that step 3 from line 191 is over and 'dat' variable is created

dat_temp <- dat %>%
  filter(!is.na(Temperature)) %>%   # remove unknowns
  mutate(group = Temperature)

dat_temp$group <- factor(dat_temp$group,
                         levels = c("Psychrophiles",
                                    "Mesophiles",
                                    "Thermophiles",
                                    "Hyperthermophiles"))

# Plotting - DOTS
ggplot(dat_temp, aes(x = GC_percent,
                     y = g4_density,
                     color = group)) +
  geom_point(size = 3) +
  # geom_smooth(method = "lm", se = FALSE) +
  theme_classic()

wilcox.test(g4_density ~ group, data = sub)



dat_temp2 <- dat_temp %>%
  mutate(group2 = ifelse(group == "Hyperthermophiles",
                         "Hyperthermophiles",
                         "Other T° archaea"))

ggplot(dat_temp2, aes(x = GC_percent,
                      y = g4_density,
                      color = group2)) +
  geom_point(size = 2.5, alpha = 0.7) +
  scale_color_manual(values = c("Hyperthermophiles" = "red",
                                "Other T° archaea" = "blue")) +
  theme_classic()


lm(g4_density ~ GC_percent + group, data = dat_temp)

model_add <- lm(g4_density ~ GC_percent + group, data = dat_temp)
model_int <- lm(g4_density ~ GC_percent * group, data = dat_temp)
anova(model_add, model_int)


summary(lm(g4_density ~ GC_percent * group, data = dat_temp))

# Comparison 1 group vs 1 group (not all together) - for EXAMPLE hyperthermo vs meso

# sub <- dat %>%
#   filter(Temperature %in% c("Hyperthermophiles", "Mesophiles")) %>%
#   mutate(group = Temperature)
# 
# ggplot(sub, aes(GC_percent, g4_density, color = group)) +
#   geom_point(size = 3) +
#   geom_smooth(method="lm", se=FALSE)

ggplot(dat_temp, aes(x = group, y = g4_density, fill = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2)


# VIOLIN PLOTS
# ggplot(dat_temp, aes(x = group, y = g4_density, fill = group)) +
#   geom_violin(trim = FALSE, alpha = 0.7) +
#   theme_classic()
# 
# ggplot(dat_temp, aes(x = group, y = g4_density, fill = group)) +
#   geom_violin(trim = FALSE, alpha = 0.7) +
#   geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
#   theme_classic()
# 
# ggplot(dat_temp, aes(x = group, y = g4_density, fill = group)) +
#   geom_violin(trim = FALSE, alpha = 0.6) +
#   geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA) +
#   geom_jitter(width = 0.1, size = 1, alpha = 0.4) +
#   theme_classic()
# 
# ggplot(dat_temp, aes(x = group, y = g4_density, fill = group)) +
#   geom_violin(trim = FALSE) +
#   stat_summary(fun = median, geom = "point", size = 2, color = "black") +
#   theme_classic()

ggplot(dat_temp, aes(x = GC_percent, y = g4_density, color = group)) +
  geom_density_2d(size = 1) +
  theme_classic()

ggplot(dat_temp, aes(GC_percent, g4_density)) +
  geom_density_2d_filled(alpha = 0.6) +
  facet_wrap(~group) +
  theme_classic()



ggplot(dat_temp, aes(GC_percent, g4_density)) +
  geom_density_2d_filled(aes(fill = group), alpha = 0.25) +
  geom_density_2d(aes(color = group), size = 1) +
  theme_classic()

dat_temp2 <- dat %>%
  filter(!is.na(Temperature)) %>%
  mutate(group2 = ifelse(Temperature == "Hyperthermophiles",
                         "Hyperthermophiles",
                         "Other T° archaea"))

ggplot(dat_temp2, aes(GC_percent, g4_density)) +
  geom_density_2d(aes(color = group2), size = 1.2) +
  scale_color_manual(values = c("Hyperthermophiles" = "red",
                                "Other T° archaea" = "blue")) +
  theme_classic()





library(ggplot2)
library(dplyr)

# ---- MODEL ----
model <- lm(g4_density ~ GC_percent + group2, data = dat_temp2)
summary_model <- summary(model)

rownames(summary_model$coefficients)

coef_table <- summary_model$coefficients

p_gc  <- signif(coef_table["GC_percent","Pr(>|t|)"], 3)
p_grp <- signif(coef_table["group2Other T° archaea","Pr(>|t|)"], 3)

# ---- PLOT ----
ggplot(dat_temp2, aes(GC_percent, g4_density)) +
  
  # 1. POINTS
  geom_point(aes(color = group2),
             size = 2.5,
             alpha = 0.7) +
  
  # 2. DENSITY CONTOURS (SEPARATE!)
  geom_density_2d(data = subset(dat_temp2, group2 == "Hyperthermophiles"),
                  aes(GC_percent, g4_density),
                  color = "red",
                  linewidth = 1) +
  
  geom_density_2d(data = subset(dat_temp2, group2 == "Other T° archaea"),
                  aes(GC_percent, g4_density),
                  color = "blue",
                  linewidth = 1) +
  
  # 3. REGRESSION LINES
  geom_smooth(aes(color = group2),
              method = "lm",
              se = FALSE,
              linewidth = 1.2) +
  
  # 4. COLORS
  scale_color_manual(values = c("Hyperthermophiles" = "red",
                                "Other T° archaea" = "blue")) +
  
  # 5. LABELS
  labs(
    x = "GC content (%)",
    y = "G4 density (per Mb)",
    color = "Group",
    title = "G4 density vs GC content across T°-adapted archaea",
    subtitle = "Linear model: G4 ~ GC + T° group"
  ) +
  
  # 6. STATISTICS ANNOTATION
  annotate("text",
           x = min(dat_temp2$GC_percent) + 2,
           y = max(dat_temp2$g4_density),
           hjust = 0,
           size = 4,
           label = paste0(
             "GC effect: p = ", p_gc,
             "\nGroup effect: p = ", p_grp
           )) +
  
  # 7. CLEAN THEME
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )





#$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
#$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
#$$$$$$$$$$$$$$$$ GC% vs G4 density $$$$$$$$$$$$$$$$$$$$$$$$$$ - pH!!!
#$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
#$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$

# assuming that step 3 from line 191 is over and 'dat' variable is created

unique(dat$pH)

dat_pH <- dat %>%
  filter(!is.na(pH)) %>%   # remove unknowns
  mutate(group = pH)

dat_pH$group <- factor(dat_pH$group,
                         levels = c("Alkaliphiles",
                                    "Acidophiles"))

# Plotting - DOTS
ggplot(dat_pH, aes(x = GC_percent,
                     y = g4_density,
                     color = group)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE) +
  theme_classic()

wilcox.test(g4_density ~ group, data = dat_pH)



dat_pH2 <- dat_pH %>%
  mutate(group = ifelse(group == "Alkaliphiles",
                         "Alkaliphiles",
                         "Acidophiles"))

ggplot(dat_pH2, aes(x = GC_percent,
                      y = g4_density,
                      color = group)) +
  geom_point(size = 2.5, alpha = 0.7) +
  scale_color_manual(values = c("Alkaliphiles" = "red",
                                "Acidophiles" = "blue")) +
  theme_classic()


lm(g4_density ~ GC_percent + group, data = dat_pH)
lm(g4_density ~ GC_percent * group, data = dat_pH)

summary(lm(g4_density ~ GC_percent + group, data = dat_pH))

# Comparison 1 group vs 1 group (not all together) - for EXAMPLE hyperthermo vs meso

# sub <- dat %>%
#   filter(Temperature %in% c("Hyperthermophiles", "Mesophiles")) %>%
#   mutate(group = Temperature)
# 
# ggplot(sub, aes(GC_percent, g4_density, color = group)) +
#   geom_point(size = 3) +
#   geom_smooth(method="lm", se=FALSE)

ggplot(dat_pH, aes(x = group, y = g4_density, fill = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2)


# VIOLIN PLOTS
# ggplot(dat_pH, aes(x = group, y = g4_density, fill = group)) +
#   geom_violin(trim = FALSE, alpha = 0.7) +
#   theme_classic()
# 
# ggplot(dat_pH, aes(x = group, y = g4_density, fill = group)) +
#   geom_violin(trim = FALSE, alpha = 0.7) +
#   geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
#   theme_classic()
# 
# ggplot(dat_pH, aes(x = group, y = g4_density, fill = group)) +
#   geom_violin(trim = FALSE, alpha = 0.6) +
#   geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA) +
#   geom_jitter(width = 0.1, size = 1, alpha = 0.4) +
#   theme_classic()
# 
# ggplot(dat_pH, aes(x = group, y = g4_density, fill = group)) +
#   geom_violin(trim = FALSE) +
#   stat_summary(fun = median, geom = "point", size = 2, color = "black") +
#   theme_classic()

ggplot(dat_pH, aes(x = GC_percent, y = g4_density, color = group)) +
  geom_density_2d(size = 1) +
  theme_classic()

ggplot(dat_pH, aes(GC_percent, g4_density)) +
  geom_density_2d_filled(alpha = 0.6) +
  facet_wrap(~group) +
  theme_classic()


ggplot(dat_pH, aes(GC_percent, g4_density, color = group)) +
  geom_point()

ggplot(dat_pH, aes(GC_percent, g4_density, color = group)) +
  geom_point(alpha = 0.5) +
  geom_density_2d()

ggplot(dat_pH, aes(GC_percent, g4_density)) +
  geom_density_2d_filled(aes(fill = group), alpha = 0.25) +
  geom_density_2d(aes(color = group), size = 1) +
  theme_classic()

dat_pH2 <- dat %>%
  filter(!is.na(pH)) %>%
  mutate(group = ifelse(pH == "Alkaliphiles",
                        "Alkaliphiles",
                        "Acidophiles"))

ggplot() +
  geom_density_2d(data = subset(dat_pH2, group == "Alkaliphiles"),
                  aes(GC_percent, g4_density),
                  color = "red", size = 1.2) +
  geom_density_2d(data = subset(dat_pH2, group == "Acidophiles"),
                  aes(GC_percent, g4_density),
                  color = "blue", size = 1.2) +
  theme_classic()


##----------------------------------------------------------------









library(ggplot2)
library(dplyr)

# ---- MODEL ----
model <- lm(g4_density ~ GC_percent * group, data = dat_pH2)
# model <- lm(g4_density ~ GC_percent + group, data = dat_pH2)
summary_model <- summary(model)

rownames(summary_model$coefficients)

coef_table <- summary_model$coefficients

p_gc  <- signif(coef_table["GC_percent","Pr(>|t|)"], 3)
p_grp <- signif(coef_table["groupAlkaliphiles","Pr(>|t|)"], 3)

# ---- PLOT ----
ggplot(dat_pH2, aes(GC_percent, g4_density)) +
  
  # 1. POINTS
  geom_point(aes(color = group),
             size = 2.5,
             alpha = 0.7) +
  
  # 2. DENSITY CONTOURS (SEPARATE!)
  geom_density_2d(data = subset(dat_pH2, group == "Alkaliphiles"),
                  aes(GC_percent, g4_density),
                  color = "red",
                  linewidth = 1) +
  
  geom_density_2d(data = subset(dat_pH2, group == "Acidophiles"),
                  aes(GC_percent, g4_density),
                  color = "blue",
                  linewidth = 1) +
  
  # 3. REGRESSION LINES
  geom_smooth(aes(color = group),
              method = "lm",
              se = FALSE,
              linewidth = 1.2) +
  
  # 4. COLORS
  scale_color_manual(values = c("Alkaliphiles" = "red",
                                "Acidophiles" = "blue")) +
  
  # 5. LABELS
  labs(
    x = "GC content (%)",
    y = "G4 density (per Mb)",
    color = "Group",
    title = "G4 density vs GC content across pH-adapted archaea",
    subtitle = "Linear model: G4 ~ GC + pH group"
  ) +
  
  # 6. STATISTICS ANNOTATION
  annotate("text",
           x = min(dat_pH2$GC_percent) + 2,
           y = max(dat_pH2$g4_density),
           hjust = 0,
           size = 4,
           label = paste0(
             "GC effect: p = ", p_gc,
             "\nGroup effect: p = ", p_grp
           )) +
  
  # 7. CLEAN THEME
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )
