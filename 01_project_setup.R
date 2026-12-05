# RNA-seq Differential Gene Expression Project

# Set working directory
setwd("C:/Users/shara/Desktop/RNA_Seq_Differential_Expression")

# Create project folders
dir.create("data", showWarnings = FALSE)
dir.create("scripts", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
dir.create("graphs", showWarnings = FALSE)

# Check created folders
list.files()
# Load RNA-seq raw count data

count_data <- read.delim(
  "data/GSE47462_Raw_counts_Refseq_genes.txt",
  header = TRUE
)

# Display first six rows
head(count_data)

# Check dataset dimensions
dim(count_data)

# Check dataset dimensions
dim(count_data)

# Display column names
colnames(count_data)

# Check first 10 gene names
head(count_data$symbol, 10)

# Check dataset structure
str(count_data)

summary(count_data[, 2:6])

# Count the number of samples
ncol(count_data) - 1

# Display all sample names
colnames(count_data)[-1]

# Check the first 10 gene records
head(count_data, 10)

# Display all sample names
sample_names <- colnames(count_data)[-1]

print(sample_names)

# Count sample labels
table(sub(".*_", "", sample_names))

data.frame(
  Sample_ID = sample_names
)

# Get all sample names
sample_names <- colnames(count_data)[-1]

# Extract the tissue type from each sample name
sample_type <- sub(".*_", "", sample_names)

# Count samples in each tissue group
table(sample_type)


# Identify patients with both normal and IDC samples

patient_table <- table(
  sample_info$Patient,
  sample_info$Condition
)

paired_patients <- rownames(patient_table)[
  patient_table[, "normal"] > 0 &
    patient_table[, "IDC"] > 0
]

# Display paired patients
print(paired_patients)

# Count paired patients
length(paired_patients)





# Display samples from the 11 paired patients

paired_sample_info <- sample_info[
  sample_info$Patient %in% paired_patients &
    sample_info$Condition %in% c("normal", "IDC"),
]

# Display the selected sample information
print(paired_sample_info)

# Count samples in each condition
table(paired_sample_info$Condition)






# Count samples for each patient and condition

patient_condition_counts <- table(
  paired_sample_info$Patient,
  paired_sample_info$Condition
)

print(patient_condition_counts)




# Find patients with more than one sample
# in either condition

print(
  patient_condition_counts[
    rowSums(patient_condition_counts) > 2,
  ]
)



# Display the complete patient-wise sample count table

print(patient_condition_counts)




# Display all selected sample names

print(paired_sample_info)




# Step 1: Identify patients with exactly
# one normal and one IDC sample

clean_paired_patients <- rownames(patient_condition_counts)[
  patient_condition_counts[, "normal"] == 1 &
    patient_condition_counts[, "IDC"] == 1
]

# Display selected patients
print(clean_paired_patients)

# Count selected patients
length(clean_paired_patients)


# Step 2: Select their sample information

final_sample_info <- sample_info[
  sample_info$Patient %in% clean_paired_patients &
    sample_info$Condition %in% c("normal", "IDC"),
]

# Arrange samples by patient and condition
final_sample_info <- final_sample_info[
  order(final_sample_info$Patient,
        final_sample_info$Condition),
]

# Display final sample information
print(final_sample_info)


# Step 3: Extract the corresponding raw counts

final_counts <- count_data[
  ,
  c("symbol", final_sample_info$Sample_ID)
]

# Convert gene symbols into row names
rownames(final_counts) <- final_counts$symbol

# Remove the symbol column
final_counts <- final_counts[, -1]


# Step 4: Check the final dataset

dim(final_counts)

table(final_sample_info$Condition)

head(final_counts)







# Save selected raw gene counts
write.csv(
  final_counts,
  "data/selected_raw_counts.csv",
  row.names = TRUE
)

# Save sample information
write.csv(
  final_sample_info,
  "data/selected_sample_information.csv",
  row.names = FALSE
)





if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("DESeq2")