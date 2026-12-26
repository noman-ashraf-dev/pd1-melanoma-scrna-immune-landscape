# install.packages("readxl")   # run once if readxl is missing
library(readxl)
# run from the repository root

# expression file
expr <- read_excel("data/GSE78220_PatientFPKM.xlsx")
dim(expr)
names(expr)
as.data.frame(expr[1:5, 1:6])

# response labels from the series matrix
lines <- readLines(gzfile("data/GSE78220_series_matrix.txt.gz"))
chars <- grep("^!Sample_(title|characteristics_ch1)", lines, value = TRUE)
writeLines(substr(chars, 1, 400))
