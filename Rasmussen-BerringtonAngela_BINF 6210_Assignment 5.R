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
library(DECIPHER)
library(cluster)
library(pvclust)
library(clValid)

#Set working directory.
setwd("~/Library/CloudStorage/OneDrive-UniversityofGuelph/BINF 6210/Assignment 5")

#From the family Diplodactylidae, species from genera Bavayia, Correlophus, Dierogekko, Oedodera, & Rhacodactylus were clustered based upon 3 different genes: a mitochondrial gene, COI, as well as nuclear genes, MXRA5 & RAG1. Certain species from the selected genera (i.e., Correlophus belepenis), were omitted due to low numbers of available sequences, making clustering difficult. Species that did not have any available sequences for any of the 3 genes were omitted. Additionally, short sequences were omitted (i.e., COI sequences below 580 base pairs in length). 

#Create vector including ascension numbers for COI sequences used from Genbank. Sequences were previously compared in MEGA to make sure they were properly ID'd. 
COI.Genbank.Bavayia <- c("KX984970.1", "KX984971.1", "KX984972.1", "KX984973.1", "KX984975.1", "KX984976.1", "KX984978.1", "KX984979.1", "KX984980.1", "KX984981.1", "KX984982.1", "KX984983.1", "KX984998.1", "KX984999.1", "KX985000.1", "KX985001.1", "KX985055.1", "KX985057.1", "KX985058.1", "KX985059.1", "KX985060.1", "KX985002.1", "KX985003.1", "KX985004.1", "KX985005.1", "KX985006.1", "KX985007.1", "KX985009.1", "KX985010.1", "KX985013.1", "KX985014.1", "KX985015.1", "KX985016.1", "KX985018.1", "KX985021.1", "KX985022.1", "KX985023.1", "KX985024.1", "KX985025.1", "KX985026.1", "KX985027.1", "KX985131.1", "KX985134.1", "KX985135.1", "KX985136.1", "KX985137.1", "KX985138.1", "KX985139.1")

COI.Genbank.Correlophus <- c("KX985494.1", "KX985495.1", "KX985496.1")

COI.Genbank.Dierogekko <- c("KX985275.1", "KX985276.1", "KX985278.1", "KX985279.1", "KX985280.1", "KX985281.1", "KX985282.1", "KX985283.1", "KX985284.1", "KX985285.1", "KX985287.1", "KX985288.1", "KX985289.1", "KX985290.1", "KX985291.1", "KX985294.1", "KX985295.1", "KX985296.1", "KX985297.1", "KX985298.1", "KX985301.1", "KX985302.1", "KX985303.1", "KX985304.1", "KX985305.1", "KX985306.1", "KX985307.1", "KX985308.1", "KX985309.1", "KX985310.1", "KX985312.1", "KX985313.1", "KX985314.1", "KX985315.1", "KX985316.1")

COI.Genbank.Oedodera <- c("KX985558.1", "KX985559.1", "KX985560.1")

COI.Genbank.Rhacodactylus <- c("KX985487.1", "KX985572.1", "KX985573.1", "KX985574.1")

#Vectors for each genera grouped together.
COI.Genbank <- c(COI.Genbank.Bavayia, COI.Genbank.Correlophus, COI.Genbank.Dierogekko, COI.Genbank.Oedodera, COI.Genbank.Rhacodactylus)

#Read the data from GenBank.
Genbank.import.COI <- read.GenBank(COI.Genbank, 
                                   seq.names = COI.Genbank, 
                                   species.names = TRUE, 
                                   as.character = TRUE)

#Load COI sequences from fasta file produced from Genbank into DNAstring set. Then convert to vector so that sequences can be trimmed to actual length. This allows for an accurate histogram of sequence length to be produced, and for better alignment at a future step.
COI.sequences <- readDNAStringSet(filepath = "COI.Sequences.fas",
                                  format = "fasta",
                                  use.names = TRUE)%>%
  as.vector()%>%
  str_remove_all(pattern = "-")

#Create histogram of accurate sequence length.  
hist.default(str_count(COI.sequences), 
             breaks = c(580, 590, 600, 610, 620, 630, 640, 650, 660), 
             xlab = "Sequence Length (bp)",
             main = "Histogram of COI Sequence Lengths among Diplodactylidae",
             col = "pink")

#Create vector including ascension numbers for MXRA5 sequences used from Genbank. Sequences were previously compared in MEGA to make sure they were properly ID'd. 
MXRA5.Genbank.Bavayia <- c("KU157587.1", "KU157590.1", "KU157582.1", "KU157583.1", "KU157589.1", "KU157593.1", "KU157594.1", "KU157595.1", "KU157596.1", "KU157597.1", "KU157623.1", "KU157602.1", "KU157603.1", "KU157588.1", "KU157604.1", "KU157605.1", "KU157606.1", "KU157607.1", "KU157608.1", "KU157609.1", "KU157610.1", "KU157584.1", "KU157585.1", "KU157586.1", "KU157614.1", "KU157615.1", "KU157616.1", "KU157617.1", "KU157618.1", "KU157619.1", "KU157620.1")

MXRA5.Genbank.Correlophus <- c("KU157724.1", "KU157725.1", "KU157726.1", "KU157727.1", "KU157728.1", "KU157736.1", "KU157737.1", "KU157738.1", "KU157739.1", "KU157740.1", "KU157741.1")

MXRA5.Genbank.Dierogekko <- c("KU157626.1", "KU157627.1", "KU157628.1", "KU157629.1", "KU157631.1", "KU157632.1", "KU157633.1", "KU157634.1", "KU157635.1", "KU157636.1", "KU157637.1", "KU157638.1", "KU157639.1", "KU157640.1", "KU157641.1", "KU157642.1", "KU157643.1", "KU157644.1", "KU157645.1", "KU157646.1", "KU157647.1", "KU157648.1", "KU157649.1", "KU157651.1", "KU157652.1", "KU157653.1", "KU157654.1")

MXRA5.Genbank.Oedodera <- c("KU157661.1", "KU157662.1", "KU157663.1")

MXRA5.Genbank.Rhacodactylus <- c("KU157664.1", "KU157665.1", "KU157666.1", "KU157667.1", "KU157668.1", "KU157669.1", "KU157670.1", "KU157671.1")

#Vectors for each genera grouped together.
MXRA5.Genbank <- c(MXRA5.Genbank.Bavayia, MXRA5.Genbank.Correlophus, MXRA5.Genbank.Dierogekko, MXRA5.Genbank.Oedodera, MXRA5.Genbank.Rhacodactylus)

#Read the data from GenBank.
Genbank.import.MXRA5 <- read.GenBank(MXRA5.Genbank, 
                                     seq.names = MXRA5.Genbank, 
                                     species.names = TRUE, 
                                     as.character = TRUE)

#Load MXRA5 sequences from fasta file produced from Genbank into DNAstring set. Then convert to vector so that sequences can be trimmed to actual length. This allows for an accurate histogram of sequence length to be produced, and for better alignment at a future step.
MXRA5.sequences <- readDNAStringSet(filepath = "MXRA5.Sequences.fas",
                                    format = "fasta",
                                    use.names = TRUE)%>%
  as.vector()%>%
  str_remove_all(pattern = "-")

#Create histogram of accurate sequence length.
hist.default(str_count(MXRA5.sequences), 
             breaks = c(790, 800, 810, 820, 830, 840, 850), 
             xlab = "Sequence Length (bp)",
             main = "Histogram of MXRA5 Sequence Lengths among Diplodactylidae",
             col = "blue")

#Create vector including ascension numbers for RAG1 sequences used from Genbank. Sequences were previously compared in MEGA to make sure they were properly ID'd. 
RAG1.Genbank.Bavayia <- c("JX024466.1", "KU157931.1", "HQ426264.1", "JX024467.1", "KU157924.1", "KU157934.1", "KU157935.1", "KU157936.1", "KU157937.1", "KU157959.1", "JX024470.1", "KU157942.1", "KU157943.1", "JX024471.1", "KU157929.1", "KU157945.1", "KU157946.1", "KU157947.1", "JX024472.1", "KU157948.1", "KU157949.1", "JX024474.1", "KU157926.1", "KU157927.1", "KU157928.1", "KU157951.1", "KU157952.1", "KU157953.1", "KU157954.1", "KU157956.1", "JX024476.1", "KU157957.1", "KU157958.1")

RAG1.Genbank.Correlophus <- c("EF534778.1", "JX024477.1", "JX024480.1", "JX024481.1", "JX024482.1", "JX024483.1", "JX024484.1", "JX024485.1", "JX024486.1", "JX024487.1", "JX024488.1")

RAG1.Genbank.Dierogekko <- c("JX024490.1", "KU157961.1", "KU157962.1", "KU157963.1", "KU157964.1", "KU157965.1", "JQ945306.1", "JX024491.1", "KU157966.1", "KU157967.1", "KU157968.1", "KU157969.1", "KU157970.1", "JX024493.1", "KU157972.1", "KU157973.1", "KU157974.1", "KU157976.1", "KU157977.1", "JX024495.1", "KU157979.1", "KU157980.1", "KU157981.1", "KU157982.1", "KU157983.1", "JX024497.1", "KU157984.1") 

RAG1.Genbank.Oedodera <- c("JQ173726.1", "JQ945318.1", "KU157988.1", "KU157989.1")

RAG1.Genbank.Rhacodactylus <- c("JX024511.1", "JX024512.1", "JX024513.1", "JX024514.1", "JX024515.1", "JX024516.1", "JX024517.1", "JX024520.1", "JX024521.1")

#Vectors for each genera grouped together.
RAG1.Genbank <- c(RAG1.Genbank.Bavayia, RAG1.Genbank.Correlophus, RAG1.Genbank.Dierogekko, RAG1.Genbank.Oedodera, RAG1.Genbank.Rhacodactylus)

#Read the data from GenBank.
Genbank.import.RAG1 <- read.GenBank(RAG1.Genbank, 
                                    seq.names = RAG1.Genbank, 
                                    species.names = TRUE, 
                                    as.character = TRUE)

#Load RAG1 sequences from fasta file produced from Genbank into DNAstring set. Then convert to vector so that sequences can be trimmed to actual length. This allows for an accurate histogram of sequence length to be produced, and for better alignment at a future step.
RAG1.sequences <- readDNAStringSet(filepath = "RAG1.Sequences.fas",
                                   format = "fasta",
                                   use.names = TRUE)%>%
  as.vector()%>%
  str_remove_all(pattern = "-")

#Create histogram of accurate sequence length.
hist.default(str_count(RAG1.sequences), 
             breaks = c(1000, 1010, 1020, 1030, 1040, 1050, 1060), 
             xlab = "Sequence Length (bp)",
             main = "Histogram of RAG1 Sequence Lengths among Diplodactylidae",
             col = "green")

#####Section 2#####

#Convert back from vector to DNAstringset. Use muscle to align COI sequences contained in DNAstring set; Make sure muscle function is from the muscle package and not ape.
COI.aligned <- DNAStringSet(COI.sequences)%>%
  muscle()

#Create dataframe of voucher names and sequences.
COI.Sequences.df <- as.data.frame(COI.sequences)

#Pull species names from the list imported from GenBank and combine into the dataframe.
COI.names <- attr(Genbank.import.COI, "species")
COI.Sequences.df2 <- cbind(COI.Sequences.df, COI.names)

#Convert aligned COI sequences to DNAbin. Use DNAbin to generate pairwise distance matrix.
COI.aligned.bin <- as.DNAbin(COI.aligned)
Diplodactylidae.COI.dist <- dist.dna(COI.aligned.bin, 
                                     model = "raw", 
                                     variance = FALSE, 
                                     gamma = FALSE, 
                                     pairwise.deletion = FALSE,
                                     base.freq = NULL, 
                                     as.matrix = TRUE)

#Cluster COI sequences using the complete method, then plot the clustering on a dendrogram with species names as labels. The Dunn Index was calculated for different numbers of clusters 2 and up until the highest value was found. The Dunn Index was infinite at 57 clusters, and so 57 clusters was the best clustering.
COI_cluster <- hclust(dist(Diplodactylidae.COI.dist), 
                      method = "complete", 
                      members = NULL)
plot(COI_cluster, 
     labels = COI.Sequences.df2$COI.names,
     main = "Clustering Based on COI Sequences")
COI_clustered <- cutree(COI_cluster, k = 57)
dunn(Diplodactylidae.COI.dist, COI_clustered)

#Once the number of clusters corresponding with the highest Dunn Index value was found, a Silhouette plot was produced for that number of clusters. Average silhouette width for 57 clusters is 0.61 (n = 93).
Silhouette.Plot.COI <- silhouette(COI_clustered, 
                                  dist(Diplodactylidae.COI.dist))
plot(Silhouette.Plot.COI)

#Convert back from vector to DNAstringset. Use muscle to align COI sequences contained in DNAstring set; Make sure muscle function is from the muscle package and not ape.
MXRA5.aligned <- DNAStringSet(MXRA5.sequences)%>%
  muscle()

#Create dataframe of voucher names and sequences.
MXRA5.Sequences.df <- as.data.frame(MXRA5.sequences)

#Pull species names from the list imported from GenBank and combine into the dataframe.
MXRA5.names <- attr(Genbank.import.MXRA5, "species")
MXRA5.Sequences.df2 <- cbind(MXRA5.Sequences.df, MXRA5.names)

#Convert aligned COI sequences to DNAbin. Use DNAbin to generate pairwise distance matrix.
MXRA5.aligned.bin <- as.DNAbin(MXRA5.aligned)
Diplodactylidae.MXRA5.dist <- dist.dna(MXRA5.aligned.bin, 
                                       model = "raw", 
                                       variance = FALSE, 
                                       gamma = FALSE, 
                                       pairwise.deletion = FALSE,
                                       base.freq = NULL, 
                                       as.matrix = TRUE)

#Cluster MXRA5 sequences using the complete method, then plot the clustering on a dendrogram with species names as labels. The Dunn Index was calculated for different numbers of clusters 2 and up until the highest value was found. The Dunn Index was infinite at 42 clusters, and so 42 clusters was the best clustering.
MXRA5_cluster <- hclust(dist(Diplodactylidae.MXRA5.dist), 
                        method = "complete", 
                        members = NULL)
plot(MXRA5_cluster, 
     labels = MXRA5.Sequences.df2$MXRA5.names,
     main = "Clustering Based on MXRA5 Sequences")
MXRA5_clustered <- cutree(MXRA5_cluster, k = 42)
dunn(Diplodactylidae.MXRA5.dist, MXRA5_clustered)

#Once the number of clusters corresponding with the highest Dunn Index value was found, a Silhouette plot was produced for that number of clusters. Average silhouette width for 42 clusters is 0.66 (n = 80).
Silhouette.Plot.MXRA5 <- silhouette(MXRA5_clustered, 
                                    dist(Diplodactylidae.MXRA5.dist))
plot(Silhouette.Plot.MXRA5)

#Convert back from vector to DNAstringset. Use muscle to align COI sequences contained in DNAstring set; Make sure muscle function is from the muscle package and not ape.
RAG1.aligned <- DNAStringSet(RAG1.sequences)%>%
  muscle()

#Create dataframe of voucher names and sequences.
RAG1.Sequences.df <- as.data.frame(RAG1.sequences)

#Pull species names from the list imported from GenBank and combine into the dataframe.
RAG1.names <- attr(Genbank.import.RAG1, "species")
RAG1.Sequences.df2 <- cbind(RAG1.Sequences.df, RAG1.names)

#Convert aligned COI sequences to DNAbin. Use DNAbin to generate pairwise distance matrix.
RAG1.aligned.bin <- as.DNAbin(RAG1.aligned)
Diplodactylidae.RAG1.dist <- dist.dna(RAG1.aligned.bin, 
                                      model = "raw", 
                                      variance = FALSE, 
                                      gamma = FALSE, 
                                      pairwise.deletion = FALSE,
                                      base.freq = NULL, 
                                      as.matrix = TRUE)

#Cluster COI sequences using the complete method, then plot the clustering on a dendrogram with species names as labels. The Dunn Index was calculated for different numbers of clusters 2 and up until the highest value was found. The Dunn Index was infinite at 38 clusters, and so 38 clusters was the best clustering.
RAG1_cluster <- hclust(dist(Diplodactylidae.RAG1.dist), 
                       method = "complete", 
                       members = NULL)
plot(RAG1_cluster, 
     labels = RAG1.Sequences.df2$RAG1.names,
     main = "Clustering Based on RAG1 Sequences")
RAG1_clustered <- cutree(RAG1_cluster, k = 38)
dunn(Diplodactylidae.RAG1.dist, RAG1_clustered)

#Once the number of clusters corresponding with the highest Dunn Index value was found, a Silhouette plot was produced for that number of clusters. Average silhouette width for 38 clusters is 0.77 (n = 84).
Silhouette.Plot.RAG1 <- silhouette(RAG1_clustered, 
                                   dist(Diplodactylidae.RAG1.dist))
plot(Silhouette.Plot.RAG1)
