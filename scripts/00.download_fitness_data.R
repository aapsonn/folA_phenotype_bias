# Author: Andrei Papkou (aapsonn@gmail.com)
# Download the DHFR fitness data (Papkou et al. 2023, Science) from Zenodo and check its MD5.
# A copy is already in in_data/; this script only re-creates it.
url <- "https://zenodo.org/records/13837982/files/fitness_data_wt.csv?download=1"
out <- "in_data/fitness_data_wt.csv"
md5 <- "e13e6ff22e279b18059076158d48e9c7"
if (!file.exists(out)) download.file(url, out, mode = "wb")
stopifnot(unname(tools::md5sum(out)) == md5)
cat("OK:", out, "\n")
