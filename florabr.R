#######################################################
# Script: Flora do Brasil - Accepted Names and Synonyms
# + Export of file containing only accepted names
#######################################################

library(florabr)
library(dplyr)

# 1. Set Directory
my_dir <- "C:/Users/Usuário/Desktop/ScriptRnovo2.1"

# Create folder if it does not exist
if (!dir.exists(my_dir)) {
  dir.create(my_dir, recursive = TRUE)
}

# 2. Download data (if necessary)
message("Checking/Downloading Flora do Brasil data...")
get_florabr(
  output_dir = my_dir,
  data_version = "latest",
  overwrite = FALSE
)

# 3. Load the COMPLETE database
# 'complete' ensures synonym and ID columns are included
message("Loading database (this may take a minute)...")
bf <- load_florabr(
  data_dir = my_dir, 
  data_version = "Latest_available", 
  type = "complete"
)

# 4. Filter ACCEPTED NAMES in the Mixed Ombrophyllous Forest (FOM)
message("Filtering accepted species...")
accepted_fom <- select_species(
  data = bf,
  include_subspecies = TRUE,
  include_variety = TRUE,
  group = "Angiosperms",
  biome = "Atlantic_Forest",
  filter_biome = "in",
  vegetation = "Mixed_Ombrophyllous_Forest",
  filter_vegetation = "in",
  taxonomicStatus = "Accepted"
)

# 5. Retrieve SYNONYMS linked to accepted names
# 'acceptedNameUsageID' links synonyms to accepted names
accepted_ids <- accepted_fom$taxonID

message("Searching for corresponding synonyms...")
synonyms_fom <- bf %>%
  filter(taxonomicStatus %in% c(
    "Synonym",
    "Heterotypic Synonym",
    "Homotypic Synonym"
  )) %>%
  filter(acceptedNameUsageID %in% accepted_ids)

# 6. Merge ACCEPTED NAMES + SYNONYMS
final_result <- bind_rows(accepted_fom, synonyms_fom) %>%
  arrange(acceptedNameUsageID, taxonomicStatus)

# 7. Export ACCEPTED NAMES + SYNONYMS
file_path_complete <- file.path(
  my_dir,
  "flora_fom_with_synonyms_final.csv"
)

write.table(
  final_result,
  file = file_path_complete,
  row.names = FALSE,
  sep = ";",
  dec = ",",
  fileEncoding = "UTF-8"
)

# 8. Export ONLY ACCEPTED NAMES
file_path_accepted <- file.path(
  my_dir,
  "flora_fom_accepted_names_only.csv"
)

write.table(
  accepted_fom,
  file = file_path_accepted,
  row.names = FALSE,
  sep = ";",
  dec = ",",
  fileEncoding = "UTF-8"
)

# 9. Final messages
cat("\n--- PROCESS COMPLETED ---\n")
cat("File with accepted names + synonyms:\n", file_path_complete, "\n")
cat("File with accepted names only:\n", file_path_accepted, "\n")
cat("Total accepted names:", nrow(accepted_fom), "\n")
cat("Total synonyms found:", nrow(synonyms_fom), "\n")