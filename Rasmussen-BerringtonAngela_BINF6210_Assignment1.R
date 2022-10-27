#####

#Load necessary libraries.
library(tidyverse)
library(seqinr)
library(ape)

#Set working directory.
setwd("~/Library/CloudStorage/OneDrive-UniversityofGuelph/BINF 6210/Assignment 1")

#Import sequence data into R.
Diplodactylidae <- read_tsv("http://www.boldsystems.org/index.php/API_Public/combined?taxon=Diplodactylidae&format=tsv")

#Convert data into readable table.
write_tsv(Diplodactylidae, 
          "Diplodactylidae_BOLD_data.tsv")
Diplodactylidae <- read_tsv("Diplodactylidae_BOLD_data.tsv")

#Create dataframe only containing the species names, their process ids, BINs, and their associated COI sequence.
Diplodactylidae2 <- Diplodactylidae[, c("species_name", 
                                        "processid", 
                                        "bin_uri", 
                                        "nucleotides")]

#List number of unique species and BINs.
length(unique(Diplodactylidae2$species_name))
length(unique(Diplodactylidae2$bin_uri))

#Import Diplodactylidae + outgroup sequences as FASTA from working directory; Sequences were taken from BOLD but were modified to be the same length in MEGA11.
Diplodactylidae.FASTA <- read.FASTA("Diplodactylidae.fas")

#Align sequences.
alview(Diplodactylidae.FASTA, 
       file = "DNA.Aligned", 
       uppercase = TRUE)
read.alignment(file = "Diplodactylidae.fas", 
               format = "fasta", 
               forceToLower = FALSE)

#Plot graph of base pairs for each sequence to visualize the conservation of basepairs between species and genera.
image.DNAbin(Diplodactylidae.FASTA, 
             bg = "white", 
             xlab = "Base Pair", 
             ylab = "Sequence Number", 
             show.labels = FALSE, 
             legend = TRUE, 
             grid = FALSE)

#Compute matrix of pairwise distances, saved as matrix.
Diplodactylidae.dist.matrix <- dist.dna(Diplodactylidae.FASTA, 
                                        model = "indel", 
                                        variance = FALSE, 
                                        gamma = FALSE, 
                                        pairwise.deletion = FALSE, 
                                        base.freq = NULL, 
                                        as.matrix = TRUE)

#Compute matrix again, but save as dist.
Diplodactylidae.dist <- dist.dna(Diplodactylidae.FASTA, 
                                 model = "raw", 
                                 variance = FALSE, 
                                 gamma = FALSE, 
                                 pairwise.deletion = FALSE, 
                                 base.freq = NULL, 
                                 as.matrix = FALSE)

#Put specimens into unrooted tree.
Diplodactylidae.tree <- nj(Diplodactylidae.dist)
Dip.tree.unrooted <- plot.phylo(Diplodactylidae.tree, 
                               type = "phylogram", 
                               use.edge.length = TRUE, 
                               node.pos = NULL, 
                               show.tip.label = TRUE, 
                               edge.color = NULL, 
                               edge.width = NULL, 
                               edge.lty = NULL, 
                               node.color = NULL, 
                               node.width = NULL, 
                               node.lty = NULL, 
                               font = 1, 
                               label.offset = FALSE)

#Root tree using "GBMND3939-21|Eublepharis hardwickii|COI-5P|MW326648" as outgroup
Dip.tree.rooted <- root.phylo(Diplodactylidae.tree, 
                              outgroup = "GBMND3939-21|Eublepharis hardwickii|COI-5P|MW326648", 
                              resolve.root = TRUE)
is.rooted.phylo(Dip.tree.rooted)

#Plot rooted tree as a phylogram.
plot.phylo(Dip.tree.rooted, 
           type = "phylogram")

