# package setup - bioconductor stuff (installs only if missing)
if(!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager")
if(!requireNamespace("limma", quietly=TRUE))
  BiocManager::install("limma")
# browseVignettes("limma")

if(!requireNamespace("edgeR", quietly=TRUE))
  BiocManager::install("edgeR")
# browseVignettes("edgeR")

library(limma)
library(edgeR)


# load data
counts <- read.table(file="data/Counts2025.csv", 
                     header=TRUE, 
                     row.names=1, 
                     sep=",") 

View(counts) 

design <- read.table(file="data/Metadata2025.csv", 
                     header=TRUE, 
                     row.names=1, 
                     sep="," ,
                     stringsAsFactors= TRUE) # need factors for tissue/donor info

View(design) 


# sanity check - do names match?
all(colnames(counts)==rownames(design)) #nope, FALSE

# fix the row names issue
rownames(design) <- paste(design$Tissue, design$Donor, sep="_")
head(design) 

# reorder to match counts
design <- design[colnames(counts), ]
all(colnames(counts)==rownames(design)) # should be TRUE now
View(design)


# filter out lowly expressed genes
# keep genes with at least 10 reads somewhere
reads <- counts>=10 
head(reads)
sum(reads) 

howManyTimes <- apply(reads,1,sum)

filteringcounts <- counts[howManyTimes >= 1,]

dim(filteringcounts) 


# setup for limma
dge <- DGEList(counts = filteringcounts,  group = design$Tissue)
dge$samples 

# design matrix for linear model
designMatrix <- model.matrix(~0+Tissue,data=design) # no intercept

# limma does weird things with names so forcing them
colnames(designMatrix)  <- levels(design$Tissue)
designMatrix

colnames(designMatrix) 

dge <- calcNormFactors(dge) # TMM normalization

# voom transformation - log2 + weights
dge <- voom(dge, designMatrix, plot=TRUE)


# PCA to see which samples cluster together
plotMDS(dge,
        col=rainbow(6)[design$Tissue], 
        pch=16)

legend("topright", 
       legend = levels(design$Tissue),
       pch = 16, 
       cex=1,    
       fill=rainbow(6)[unique(design$Tissue)]) 

# simple pairwise comparison
comparison <- makeContrasts(KidneyVsBrain = kidney - brain, levels = designMatrix)
comparison

# differential expression for kidney vs brain

fit <- lmFit(dge, designMatrix) 

fit <- contrasts.fit(fit, comparison) 

fit <- eBayes(fit) 

res <- topTable(fit, coef="KidneyVsBrain", number=Inf) 
res 


# classify genes - up or down?
UPDOWN <- ifelse(res$logFC>0, "UP","DOWN")
UPDOWN

# sig or not? using p=0.01
DE <- ifelse(res$adj.P.Val<=0.01, "DE","notDE")
DE


GeneCategory <- factor(paste(DE, UPDOWN, sep="_")) 

# quick viz
boxplot( res$logFC ~ GeneCategory, 
         col=rainbow(4),
         ylab = "logFC", 
         horizontal= FALSE, 
         outline=FALSE) # outliers make it ugly

table(DE) 

table(GeneCategory)


# TRACK 2 - tissue specificity stuff
# need CPM values for this part
# have to make a fresh dge since voom already transformed the other one
dge_for_cpm <- DGEList(counts = filteringcounts, group = design$Tissue)
dge_for_cpm <- calcNormFactors(dge_for_cpm)
cpm_values <- cpm(dge_for_cpm, log=FALSE)  

dim(cpm_values)
head(cpm_values)

# avg expression per tissue
tissue_averages <- by(t(cpm_values), design$Tissue, colMeans)

# convert to matrix - by() gives a list so we combine manually
tissue_avg_matrix <- tissue_averages[[1]]

# stack the rest using rbind
for(i in 2:length(tissue_averages)) {
  tissue_avg_matrix <- rbind(tissue_avg_matrix, tissue_averages[[i]])
}

rownames(tissue_avg_matrix) <- names(tissue_averages)

tissue_avg_matrix <- t(tissue_avg_matrix)  # flip it - genes as rows

head(tissue_avg_matrix)
dim(tissue_avg_matrix)

# classify genes - specific, elevated, or neither
gene_classification <- rep("Not-elevated", nrow(tissue_avg_matrix))
names(gene_classification) <- rownames(tissue_avg_matrix)

# go through each gene and check the thresholds
for(i in 1:nrow(tissue_avg_matrix)) {
  gene_expr <- tissue_avg_matrix[i, ]
  max_tissue <- max(gene_expr)
  max_tissue_idx <- which.max(gene_expr)
  other_tissues <- gene_expr[-max_tissue_idx]
  
  # specific = 4x higher than others
  if(max_tissue >= 4 * max(other_tissues)) {
    gene_classification[i] <- "Tissue-specific"
  } 
  # elevated = 2x the avg of others
  else if(max_tissue >= 2 * mean(other_tissues)) {
    gene_classification[i] <- "Tissue-elevated"
  }
}

gene_classification <- factor(gene_classification, 
                              levels = c("Tissue-specific", "Tissue-elevated", "Not-elevated"))

table(gene_classification)

# count how many specific/elevated per tissue
tissue_stats <- data.frame(
  Tissue = character(),
  Specific_genes = integer(),
  Elevated_genes = integer(),
  stringsAsFactors = FALSE
)

for(tissue in colnames(tissue_avg_matrix)) {
  specific_count <- 0
  elevated_count <- 0
  
  for(i in 1:nrow(tissue_avg_matrix)) {
    gene_expr <- tissue_avg_matrix[i, ]
    max_tissue_name <- names(which.max(gene_expr))
    
    if(max_tissue_name == tissue) {
      if(gene_classification[i] == "Tissue-specific") {
        specific_count <- specific_count + 1
      } else if(gene_classification[i] == "Tissue-elevated") {
        elevated_count <- elevated_count + 1
      }
    }
  }
  
  tissue_stats <- rbind(tissue_stats, 
                        data.frame(Tissue = tissue,
                                   Specific_genes = specific_count,
                                   Elevated_genes = elevated_count))
}

print(tissue_stats)

# check if DEGs are tissue-specific/elevated
DEG_genes <- rownames(res)[res$adj.P.Val <= 0.01]
DEG_classification <- gene_classification[DEG_genes]

deg_elevated <- sum(DEG_classification == "Tissue-elevated", na.rm=TRUE)
deg_specific <- sum(DEG_classification == "Tissue-specific", na.rm=TRUE)

print("Among the DEGs from Kidney vs Brain comparison:")
print(paste("Number of tissue-elevated DEGs:", deg_elevated))
print(paste("Number of tissue-specific DEGs:", deg_specific))

# made a function to look up individual genes
gene_info_report <- function(gene_name, count_matrix = cpm_values, 
                             tissue_avg = tissue_avg_matrix, 
                             gene_class = gene_classification,
                             metadata = design) {
  
  if(!gene_name %in% rownames(count_matrix)) {
    print(paste("Error: Gene", gene_name, "not found!"))
    return(NULL)
  }
  
  avg_expression <- tissue_avg[gene_name, ]
  
  max_expr <- max(avg_expression)
  max_tissue_idx <- which.max(avg_expression)
  other_tissues <- avg_expression[-max_tissue_idx]
  
  elevated_tissues <- c()
  specific_tissues <- c()
  
  # check each tissue
  for(tissue_name in names(avg_expression)) {
    tissue_expr <- avg_expression[tissue_name]
    others <- avg_expression[names(avg_expression) != tissue_name]
    
    if(tissue_expr >= 4 * max(others)) {
      specific_tissues <- c(specific_tissues, tissue_name)
    } else if(tissue_expr >= 2 * mean(others)) {
      elevated_tissues <- c(elevated_tissues, tissue_name)
    }
  }
  
  # print info
  print("--------------------")
  print(paste("GENE EXPRESSION REPORT FOR:", gene_name))
  print("--------------------")
  
  print("1. Average expression across all tissues:")
  print(round(avg_expression, 2))
  
  print("2. Tissues where gene is ELEVATED:")
  if(length(elevated_tissues) > 0) {
    print(paste("  ", paste(elevated_tissues, collapse=", ")))
  } else {
    print("   None")
  }
  
  print("3. Tissues where gene is SPECIFIC:")
  if(length(specific_tissues) > 0) {
    print(paste("  ", paste(specific_tissues, collapse=", ")))
  } else {
    print("   None")
  }
  
  print(paste("4. Overall classification:", as.character(gene_class[gene_name])))
  
  # make some plots
  par(mfrow=c(1,2))
  
  # barplot - avg per tissue
  barplot(avg_expression, 
          main = paste("Average Expression of", gene_name),
          ylab = "CPM (counts per million)",
          xlab = "Tissue Type",
          col = rainbow(6),
          las = 2,
          cex.names = 0.8)

  
  # boxplot - variability across replicates
  gene_expr_all <- count_matrix[gene_name, ]
  
  boxplot(gene_expr_all ~ metadata$Tissue,
          main = paste("Expression Distribution of", gene_name),
          ylab = "CPM (counts per million)",
          xlab = "Tissue Type",
          col = rainbow(6),
          las = 2,
          cex.axis = 0.8)
  
  par(mfrow=c(1,1))
  
  result <- list(
    gene_name = gene_name,
    avg_expression = avg_expression,
    elevated_in = elevated_tissues,
    specific_in = specific_tissues,
    classification = as.character(gene_class[gene_name])
  )
  
  return(invisible(result))
}

# test it out with one of the DEGs
if(length(DEG_genes) > 0) {
  print("Testing function with a differentially expressed gene:")
  gene_info_report(DEG_genes[1])
}

print("--------------------")
print("TRACK 2 ANALYSIS COMPLETE!")
print("--------------------")
print("Summary:")
print(paste("- Total genes analyzed:", nrow(tissue_avg_matrix)))
print(paste("- Tissue-specific genes:", sum(gene_classification == "Tissue-specific")))
print(paste("- Tissue-elevated genes:", sum(gene_classification == "Tissue-elevated")))
print(paste("- Not-elevated genes:", sum(gene_classification == "Not-elevated")))
print("Tissue-wise statistics:")
print(tissue_stats)