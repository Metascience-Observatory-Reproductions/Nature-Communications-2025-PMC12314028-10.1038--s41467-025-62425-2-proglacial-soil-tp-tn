# Regenerate the TP and TN columns of the 'CK treatment' sheet of PMC12314028 with base R:
# set.seed(0), then rnorm() in one stream. Same recipe as replay.py; exits non-zero on any mismatch.
# Needs PMC12314028-proglacial-soil-tp-tn.csv in the working directory.

pub <- read.csv("PMC12314028-proglacial-soil-tp-tn.csv", encoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE)

set.seed(0)
junk1 <- rnorm(4770)                          # positions     0-4769 (53 blocks of 90): no published column
gen <- list()
gen[["TP"]] <- rnorm(90, 1.386, 0.07625)      # positions  4770-4859
junk2 <- rnorm(22230)                         # positions  4860-27089 (247 blocks of 90): no published column
gen[["TN"]] <- rnorm(90, 0.085, 0.01536)      # positions 27090-27179

ok <- 0; n <- 0
for (col in names(gen)) {
  k <- sum(abs(gen[[col]] - pub[[col]]) <= 0.0005 + 1e-9)      # printed value = round(generated, 3)
  cat(sprintf("%s: %d of %d values reproduced in R\n", col, k, nrow(pub)))
  ok <- ok + k; n <- n + nrow(pub)
}
cat(sprintf("\n%d of %d values reproduced in R.\n", ok, n))
quit(status = if (ok == n) 0 else 1)
