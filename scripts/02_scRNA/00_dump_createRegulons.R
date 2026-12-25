suppressPackageStartupMessages(library(SCENIC))
writeLines(capture.output(runSCENIC_2_createRegulons),
           "D:/KIRC_IJMS/results/logs/createRegulons_source.txt")
cat("dumped\n")
