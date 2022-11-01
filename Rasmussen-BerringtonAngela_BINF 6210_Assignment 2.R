#####Section 1#####

#Load necessary libraries.
library(tidyverse)
library(seqinr)
library(ape)
library(Biostrings)
library(muscle)
library(genbankr)
library(stringr)
library(phytools)

#Set working directory.
setwd("~/Library/CloudStorage/OneDrive-UniversityofGuelph/BINF 6210/Assignment 2")

#Convert text file from BOLD containing specimen information to dataframe, then convert the nucleotide column from dataframe to DNAstring set. Sequences were previously compared in MEGA to make sure they were properly ID'd. The best COI sequence (closest in length to other sequences and containing the fewest number of Ns) for each species was selected.
Diplodactylidae.COI1 <- read_tsv("COI_Diplodactylidae.txt")
Diplodactylidae.COI2 <- read_tsv("COI_outgroup.txt")
Diplodactylidae.COI1 <- as.data.frame(Diplodactylidae.COI1)
Diplodactylidae.COI2 <- as.data.frame(Diplodactylidae.COI2)
Diplodactylidae.COI <- rbind(Diplodactylidae.COI1, Diplodactylidae.COI2)
Diplodactylidae.COI.sequences <- DNAStringSet(Diplodactylidae.COI$nucleotides)

#Create histogram of COI sequence lengths to compare lengths.
hist.default(str_count(Diplodactylidae.COI$nucleotides), 
             breaks = c(630, 640, 650, 660, 670, 680), 
             xlab = "Sequence Length (bp)")

#Use muscle to align COI sequences contained in DNAstring set; Make sure muscle function is from the muscle package and not ape.
COI.aligned <- muscle(Diplodactylidae.COI.sequences, 
                      MoreArgs = "pw.gapopen=10 pw.gapext=0.1 gapopen=10 gapext=0.2", 
                      original.ordering = TRUE)

#Create vector including acenssion numbers for all sequences with MXRA5 sequences used from Genbank. Sequences were previously compared in MEGA to make sure they were properly ID'd. The best MXRA5 sequence (closest in length to other sequences and containing the fewest number of Ns) for each species was selected. Read the data from GenBank.
MXRA5.Genbank <- c("KU157743.1","KU157742.1","KU157739.1","KU157735.1","KU157728.1","KU157722.1","KU157720.1","KU157719.1","KU157715.1","KU157663.1","KU157660.1","KU157658.1","KU157656.1","KU157655.1","KU157654.1","KU157652.1","KU157649.1","KU157646.1","KU157642.1","KU157635.1","KU157634.1","KU157627.1","KU157625.1","KU157624.1","KU157623.1","KU157621.1","KU157619.1","KU157615.1","KU157612.1","KU157609.1","KU157607.1","KU157603.1","JX440568.1","KU157601.1","KU157599.1","KU157592.1","KU157590.1")
Genbank.import <- read.GenBank(MXRA5.Genbank, seq.names = MXRA5.Genbank, species.names = TRUE, as.character = TRUE)

#Load sequences from fasta file from Genbank into DNAstring set.
Diplodactylidae.MXRA5.sequences <- readDNAStringSet(filepath = "MXRA5_Diplodactylidae.fas", 
                                                    format = "fasta", 
                                                    use.names = TRUE)

#Remove dashes in sequences to show true sequence length and create histogram of MXRA5 sequence length.
Diplodactylidae.MXRA5.sequences2 <- str_remove_all(Diplodactylidae.MXRA5.sequences, pattern = "-")
hist.default(str_count(Diplodactylidae.MXRA5.sequences2), 
             breaks = c(800, 810, 820, 830, 840, 850), 
             xlab = "Sequence Length (bp)")

#Use muscle to align MXRA5 sequences.
MXRA5.aligned <- muscle(Diplodactylidae.MXRA5.sequences, 
                        MoreArgs = "pw.gapopen=10 pw.gapext=0.1 gapopen=10 gapext=0.2", 
                        original.ordering = TRUE)

#Create dataframe of voucher names and sequences.
Diplodactylidae.MXRA5.df <- as.data.frame(Diplodactylidae.MXRA5.sequences)

#Pull species names from the list imported from GenBank and combine into the dataframe.
MXRA5.names <- attr(Genbank.import, "species")
Diplodactylidae.MXRA52 <- cbind(Diplodactylidae.MXRA5.df, MXRA5.names)

#####Section 2#####

#Convert DNAstring set of aligned COI sequences to DNAbin to use to generate distance matrix.
COI.aligned.bin <- as.DNAbin(COI.aligned)

#Compute COI matrix from DNAbin and save as matrix to look for any outliers; Also needed for generation of the phylogenetic tree.
Diplodactylidae.COI.dist <- dist.dna(COI.aligned.bin, 
                                     model = "raw", 
                                     variance = FALSE, 
                                     gamma = FALSE, 
                                     pairwise.deletion = FALSE, 
                                     base.freq = NULL, 
                                     as.matrix = TRUE)

#Put COI specimens into unrooted tree using the neighbour-joining method outlined by Saitou & Nei (1987). The neighbour-joining method was selected as to avoid considering the molecular clock as COI is a gene that mutates faster than the nuclear gene MXRA5. Do not show tip labels as they will be replaced during a later step.
Diplodactylidae.COI.tree <- nj(Diplodactylidae.COI.dist)
COI.Dip.tree.unrooted <- plot.phylo(Diplodactylidae.COI.tree, 
                                type = "phylogram",  
                                show.tip.label = FALSE)

#Root COI tree using Hemidactylus frenatus (Family: Gekkonidae) as outgroup and confirm that COI tree is rooted.
COI.Dip.tree.rooted <- Diplodactylidae.COI.tree %>%
  root.phylo(outgroup = "37", 
             resolve.root = TRUE)
is.rooted.phylo(COI.Dip.tree.rooted)

#Rename tips of tree from numbered sequence to species name.
tiplabels(COI.Dip.tree.rooted$tip.label[COI.Dip.tree.rooted$tip.label==1:37] <- Diplodactylidae.COI$species_name, 
          frame = "none")

#Plot rooted tree.  
plot.phylo(COI.Dip.tree.rooted, 
           type = "phylogram", 
           show.tip.label = TRUE,
           label.offset = 0.001,
           use.edge.length = FALSE)

#Convert DNAstring set of aligned MXRA5 sequences to DNAbin to use to generate distance matrix.
MXRA5.aligned.bin <- as.DNAbin(MXRA5.aligned)

#Compute MXRA5 matrix from DNAbin and save as matrix to check for any outliers; Also needed for generation of the phylogenetic tree.
Diplodactylidae.MXRA5.dist <- dist.dna(MXRA5.aligned.bin, 
                                       model = "raw", 
                                       variance = FALSE, 
                                       gamma = FALSE, 
                                       pairwise.deletion = FALSE, 
                                       base.freq = NULL, 
                                       as.matrix = TRUE)

#Put MXRA5 specimens into unrooted tree using the neighbour-joining method outlined by Saitou & Nei (1987). The neighbour-joining method was selected as to avoid considering the molecular clock as COI is a gene that mutates faster than the nuclear gene MXRA5. Do not show tip labels as they will be replaced during a later step.
Diplodactylidae.MXRA5.tree <- nj(Diplodactylidae.MXRA5.dist)
MXRA5.Dip.tree.unrooted <- plot.phylo(Diplodactylidae.MXRA5.tree, 
                                    type = "phylogram",
                                    show.tip.label = FALSE)

#Root MXRA5 tree using Hemidactylus frenatus (Family: Gekkonidae) as the outgroup and confirm that tree is rooted.
MXRA5.Dip.tree.rooted <- Diplodactylidae.MXRA5.tree %>%
  root.phylo(outgroup = "JX440568.1 Hemidactylus frenatus voucher AMSR167808 matrix-remodelling associated 5 (mxra5) gene partial cds", 
             resolve.root = TRUE)
is.rooted.phylo(COI.Dip.tree.rooted)

#Rename tips of tree from voucher name to species name. This will make the labels used for the COI and MXRA5 trees the same to allow for comparison at a later step.
tiplabels(MXRA5.Dip.tree.rooted$tip.label <- Diplodactylidae.MXRA52$MXRA5.names, 
          frame = "none")

#Plot rooted tree as a phylogram.
plot.phylo(MXRA5.Dip.tree.rooted, 
           type = "phylogram",
           show.tip.label = TRUE,
           label.offset = .001,
           use.edge.length = FALSE)

#Use the score method to compute the topological distance between the COI and MXRA5 trees. This is used to compare the differences between the two trees:
dist.topo(COI.Dip.tree.rooted, MXRA5.Dip.tree.rooted, 
          method = "score")

#Plot both trees in a cotangleplot with COI on the left and MXRA5 on the right.
cotangleplot(COI.Dip.tree.rooted, MXRA5.Dip.tree.rooted, rotate = TRUE, use.edge.length = FALSE, type = "phylogram")
