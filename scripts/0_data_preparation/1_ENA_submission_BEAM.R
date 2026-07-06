# ENA submission
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl

# Library
library(tidyverse)

# Data
meta <- readRDS("/projects/prjs1784/salt/data/BEAM/demographics_BEAM.RDS")
head(meta)
samples <- data.frame(sampleID = c(str_c(meta$ID, "_V2"), str_c(meta$ID, "_V4"), str_c(meta$ID, "_V5")), 
                      ID = rep(meta$ID, each = 3))
meta <- meta %>% full_join(samples, by = "ID") %>% filter(!is.na(sampleID))
meta <- meta %>% filter(
    file.exists(paste0("/projects/prjs1784/salt/fastqs_ena_beam/", sampleID, "_1.fastq.gz.md5")) &
    file.exists(paste0("/projects/prjs1784/salt/fastqs_ena_beam/", sampleID, "_2.fastq.gz.md5"))
)
print(paste("Samples with md5 files:", nrow(meta)))
print(meta$ID)

templ <- meta %>% mutate(tax_id = "9606",
                            scientific_name = "Homo sapiens", 
                            sample_alias = sampleID,
                            sample_title = sampleID,
                            sample_description = "Human metagenomics",
                            `collection date` = "2021",
                            sex = Sex,
                            `geographic location (country and/or sea)` = "Netherlands") %>%
                    select(tax_id, scientific_name, sample_alias, sample_title, sample_description,
                            `collection date`, sex, `geographic location (country and/or sea)`)
head(templ)
write.table(templ, "/projects/prjs1784/salt/data/BEAM/samplesheet_beam.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(meta$sampleID)

# Filter to only samples that have both _1 and _2 md5 files
fastqs <- meta %>% mutate(
        sample = sampleID,
        study = "PRJEB111886",
        instrument_model = "Illumina NovaSeq X Plus",
        library_name = "",
        library_source = "METAGENOMIC",
        library_selection = "PCR",
        library_strategy = "WGS",
        library_layout = "PAIRED",
        forward_file_name = str_c(sampleID, '_1.fastq.gz'),
        reverse_file_name = str_c(sampleID, '_2.fastq.gz'),
        forward_file_md5 = sapply(sampleID, function(x) {
            print(paste0("/projects/prjs1784/salt/fastqs_ena_beam/", x, "_1.fastq.gz.md5"))
            md5_file <- paste0("/projects/prjs1784/salt/fastqs_ena_beam/", x, "_1.fastq.gz.md5")
            md5_content <- readLines(md5_file)
            strsplit(md5_content, " ")[[1]][1]
        }),
        reverse_file_md5 = sapply(sampleID, function(x) {
            md5_file <- paste0("/projects/prjs1784/salt/fastqs_ena_beam/", x, "_2.fastq.gz.md5")
            md5_content <- readLines(md5_file)
            strsplit(md5_content, " ")[[1]][1]
        })
        ) %>%
        select(sample, study, instrument_model, library_name,
                library_source, library_selection, library_strategy,
                library_layout, forward_file_name, reverse_file_name,
                forward_file_md5, reverse_file_md5
                )
write.table(fastqs, "/projects/prjs1784/salt/data/BEAM/fastqsheet_beam.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
