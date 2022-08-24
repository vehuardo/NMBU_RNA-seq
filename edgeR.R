

##3 installing edgeR
#if (!requireNamespace("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")
#BiocManager::install("edgeR", version = "3.8")


library(edgeR)

# The following is based on a tutorial:
# http://combine-australia.github.io/RNAseq-R/06-rnaseq-day1.html


# Read the data into R
seqdata <- read.delim("Read_counts_R.txt", stringsAsFactors = FALSE)
str(seqdata)
head(seqdata)


countdata <- seqdata[,-(1:6)]
head(countdata)

# Store GeneIDs as rownames
rownames(countdata) <- seqdata[,1]

head(countdata)

colnames(countdata)

# Requires edgeR

# Obtain CPMs
myCPM <- cpm(countdata)
# Have a look at the output
head(myCPM)

# Which values in myCPM are greater than 0.5?
thresh <- myCPM > 0.5
# This produces a logical matrix with TRUEs and FALSEs
head(thresh)
table(rowSums(thresh))

# we would like to keep genes that have at least 2 TRUES in each row of thresh
keep <- rowSums(thresh) >= 2
# Subset the rows of countdata to keep the more highly expressed genes
counts.keep <- countdata[keep,]
summary(keep)

dim(counts.keep)

plot(myCPM[,1],countdata[,1])

#Next we’ll create a DGEList object. This is an object used by edgeR to store count data. It has a number of slots for storing various parameters about the data.

y <- DGEList(counts.keep)
# have a look at y
y

names(y)

# Library size information is stored in the samples slot
y$samples

# Quality control

# Now that we have got rid of the lowly expressed genes and have our counts stored in a DGEList object, we can look at a few different plots to check that the data is good quality, and that the samples are as we would expect.
# Library sizes and distribution plots

# First, we can check how many reads we have for each sample in the y.

y$samples$lib.size

# The names argument tells the barplot to use the sample names on the x-axis
# The las argument rotates the axis names
barplot(y$samples$lib.size,names=colnames(y),las=2)
# Add a title to the plot
title("Barplot of library sizes")


#Multidimensional scaling plots
plotMDS(y)

# Get log2 counts per million
logcounts <- cpm(y,log=TRUE)
# Check distributions of samples using boxplots
boxplot(logcounts, xlab="", ylab="Log2 counts per million",las=2)
# Let's add a blue horizontal line that corresponds to the median logCPM
abline(h=median(logcounts),col="blue")
title("Boxplots of logCPMs (unnormalised)")

# We estimate the variance for each row in the logcounts matrix
var_genes <- apply(logcounts, 1, var)
head(var_genes)

# Get the gene names for the top 50 most variable genes
select_var <- names(sort(var_genes, decreasing=TRUE))[1:50]
head(select_var)

# Subset logcounts matrix
highly_variable_lcpm <- logcounts[select_var,]
dim(highly_variable_lcpm)

head(highly_variable_lcpm)

# Get some nicer colours
library(RColorBrewer)
mypalette <- brewer.pal(11,"RdYlBu")
mypalette2 <- brewer.pal(11,"PiYG")
morecols <- colorRampPalette(mypalette)
morecols2 <- colorRampPalette(mypalette2)
# Set up colour vector for celltype variable
# col.cell <- c("purple","orange")[sampleinfo$CellType]

# Plot the heatmap
library(ggplot2)
library(heatmap3)

heatmap3(highly_variable_lcpm,col=rev(morecols(50)), main="Top 50 most variable genes across samples",scale="row", cexRow=0.75, cexCol = 1)

# different palette
heatmap3(highly_variable_lcpm,col=rev(morecols2(50)), main="Top 50 most variable genes across samples",scale="row", cexRow=0.75, cexCol = 1)

?write.table
write.table(myCPM, file = "CountsPerMillion", sep = "  ")
write.table(highly_variable_lcpm, file = "Top50_logCPM", sep = "  ")

### Normalisation for composition bias

### TMM normalization is performed to eliminate composition biases between libraries (Mark D Robinson and Oshlack 2010). This generates a set of normalization factors, where the product of these factors and the library sizes defines the effective library size. The calcNormFactors function calculates the normalization factors between libraries. TMM normalisation (and most scaling normalisation methods) scale relative to one sample.

# Apply normalisation to DGEList object
y <- calcNormFactors(y)
y$samples


# The normalization factors multiply to unity across all libraries. A normalization factor below one indicates that the library size will be scaled down, as there is more suppression (i.e., composition bias) in that library relative to the other libraries. This is also equivalent to scaling the counts upwards in that sample. Conversely, a factor above one scales up the library size and is equivalent to downscaling the counts.

# The last two samples have much smaller normalisation factors, and MCL1.LA and MCL1.LB have the largest. If we plot mean difference plots using the plotMD function for these samples, we should be able to see the composition bias problem. We will use the logcounts, which have been normalised for library size, but not for composition bias.

# Plot gene-wise log-counts (log counts per million) comparing samples
par(mfrow=c(2,2))
plotMD(logcounts,column = 1)
abline(h=0,col="grey")
plotMD(logcounts,column = 2)
abline(h=0,col="grey")
plotMD(logcounts,column = 3)
abline(h=0,col="grey")
plotMD(logcounts,column = 4)
abline(h=0,col="grey")

par(mfrow=c(2,2))
plotMD(y,column = 1)
abline(h=0,col="grey")
plotMD(y,column = 2)
abline(h=0,col="grey")
plotMD(y,column = 3)
abline(h=0,col="grey")
plotMD(y,column = 4)
abline(h=0,col="grey")

# Differential expression, continue here:
http://combine-australia.github.io/RNAseq-R/06-rnaseq-day1.html
# but needs replicates...


