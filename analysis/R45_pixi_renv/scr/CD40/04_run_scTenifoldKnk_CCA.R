# AIM ---------------------------------------------------------------------
# simulate the KO of one gene (CD40 or CD40LG) in the brain IMM dataset with scTenifoldKnk
# adapted from scr/test/02_run_scTenifoldKnk_test_01.R
# the genes are filtered following the same approach used in the scTenifoldKnk QC, then the KO gene is added back
# usage (from the project root, analysis/R45_pixi_renv):
# cell selection: CCA (matrix from 03_generate_tables_scTenifoldKnk_CCA.R)
# pixi run Rscript scr/CD40/04_run_scTenifoldKnk_CCA.R CD40
# pixi run Rscript scr/CD40/04_run_scTenifoldKnk_CCA.R CD40LG

# libraries ---------------------------------------------------------------
# renv::install("cailab-tamu/scTenifoldKnk")
library(scTenifoldKnk)
library(scTenifoldNet)
library(Matrix)
library(tidyverse)

# load custom functions ---------------------------------------------------
scQC <- function(X, mtThreshold = 0.1, minLSize = 1000){
  if(class(X) == 'Seurat'){
    countMatrix <- X@assays$RNA@counts
  } else {
    countMatrix <- X
  }
  librarySize <- colSums(countMatrix)
  countMatrix <- countMatrix[,librarySize >= minLSize]
  librarySize <- colSums(countMatrix)
  mtGenes <- grep('^MT-',toupper(rownames(countMatrix)))
  nGenes <- colSums(countMatrix != 0)

  genesLM <- lm(nGenes~librarySize)
  genesLM <- as.data.frame(predict(genesLM, data.frame(librarySize), interval = 'prediction'))

  if(isTRUE(length(mtGenes) > 0)){
    mtCounts <- colSums(countMatrix[grep('^MT-',toupper(rownames(countMatrix))),])
    mtProportion <- mtCounts/librarySize
    mtLM <- lm(mtCounts~librarySize)
    mtLM <- as.data.frame(predict(mtLM, data.frame(librarySize), interval = 'prediction'))
    selectedCells <- mtCounts > mtLM$lwr & mtCounts < mtLM$upr & nGenes > genesLM$lwr & nGenes < genesLM$upr & mtProportion <= mtThreshold & librarySize < 2 * mean(librarySize)
  } else {
    selectedCells <- nGenes > genesLM$lwr & nGenes < genesLM$upr & librarySize < 2 * mean(librarySize)
  }
  selectedCells <- colnames(countMatrix)[selectedCells]
  if(class(X) == 'Seurat'){
    X <- subset(X, cells = selectedCells)
  } else {
    X <- countMatrix[,selectedCells]
  }
  return(X)
}

strictDirection <- function(X, lambda = 1){
  S <- as.matrix(X)
  S[abs(S) < abs(t(S))] <- 0
  O <- (((1-lambda) * X) + (lambda * S))
  O <- Matrix::Matrix(O)
  return(O)
}

dRegulation <- function(manifoldOutput, gKO){

  geneList <- rownames(manifoldOutput)
  geneList <- geneList[grepl('^X_', geneList)]
  geneList <- gsub('^X_','', geneList)
  nGenes <- length(geneList)

  eGenes <- nrow(manifoldOutput)/2

  eGeneList <- rownames(manifoldOutput)
  eGeneList <- eGeneList[grepl('^Y_', eGeneList)]
  eGeneList <- gsub('^Y_','', eGeneList)

  if(nGenes != eGenes){
    stop('Number of identified and expected genes are not the same')
  }
  if(!all(eGeneList == geneList)){
    stop('Genes are not ordered as expected. X_ genes should be followed by Y_ genes in the same order')
  }

  dMetric <- sapply(seq_len(nGenes), function(G){
    X <- manifoldOutput[G,]
    Y <- manifoldOutput[(G+nGenes),]
    I <- rbind(X,Y)
    O <- stats::dist(I)
    O <- as.numeric(O)
    return(O)
  })

  ### BOX-COX
  lambdaValues <- seq(-2,2,length.out = 1000)
  lambdaValues <- lambdaValues[lambdaValues != 0]
  BC <- try(MASS::boxcox(dMetric[dMetric > 0]~1, plot=FALSE, lambda = lambdaValues), silent = TRUE)
  if(class(BC) == 'try-error'){
    nD <- dMetric
  } else {
    BC <- BC$x[which.max(BC$y)]
    if(BC < 0){
      nD <- 1/(dMetric ^ BC)
    } else {
      nD <- dMetric ^ BC
    }
  }
  Z <- scale(nD)
  dOut <- data.frame(
    gene = geneList,
    distance = dMetric,
    Z = Z
  )
  dOut <- dOut[order(dOut$distance, decreasing = TRUE),]
  FC <- (dOut$distance^2)/mean((dOut$distance[-seq_len(length(gKO))]^2))
  pValues <- pchisq(q = FC,df = 1,lower.tail = FALSE)
  pAdjusted <- p.adjust(pValues, method = 'fdr')
  dOut$FC = FC
  dOut$p.value = pValues
  dOut$p.adj = pAdjusted
  dOut <- as.data.frame.array(dOut)
  return(dOut)
}

# parameters --------------------------------------------------------------
# gene to KO from the command line (default CD40)
args <- commandArgs(trailingOnly = TRUE)
gKO <- if(length(args) >= 1) args[1] else "CD40"
# cell selection
subset_id <- "CCA"
print(paste0("simulating the KO of: ",gKO," in the IMM cell selection: ",subset_id))

qc_mtThreshold = 0.1
qc_minLSize = 0
nc_lambda = 0
nc_nNet = 10
nc_nCells = 500
nc_nComp = 3
nc_scaleScores = TRUE
nc_symmetric = FALSE
nc_q = 0.9
td_K = 3
td_maxIter = 1000
td_maxError = 1e-05
td_nDecimal = 3
ma_nDim = 2
# use the cores allocated by SLURM if available
nCores = as.integer(Sys.getenv("SLURM_NTASKS", unset = parallel::detectCores()))
print(paste0("nCores: ",nCores))

# read in the data --------------------------------------------------------
# sparse matrix of raw counts (genes x cells) from 03_generate_tables_scTenifoldKnk.R
countMatrix <- readRDS(paste0("../../out/R45_pixi_renv/object/03_IMM_",subset_id,"_raw_data_scTenifoldKnk.rds"))

# explore the dataset
dim(countMatrix)
countMatrix[1:10,1:3]

# verify the presence of the gene of interest
if(!gKO %in% rownames(countMatrix)){
  stop(paste0(gKO," is not present in the count matrix"))
}

# total counts and number of positive cells
rowSums(countMatrix)[gKO]
rowSums(countMatrix > 0)[gKO]

# run the cell QC filtering -----------------------------------------------
countMatrix_QCcells <- scQC(countMatrix, mtThreshold = qc_mtThreshold, minLSize = qc_minLSize)

dim(countMatrix)
dim(countMatrix_QCcells)

rowMeans(countMatrix_QCcells != 0)[gKO]
rowSums(countMatrix_QCcells != 0)[gKO]

# gene filtering ----------------------------------------------------------
# keep the genes expressed in at least 5% of the cells, then add the KO gene back (if filtered out)
id_genes_keep <- rownames(countMatrix_QCcells)[rowMeans(countMatrix_QCcells != 0) >= 0.05]
length(id_genes_keep)
gKO %in% id_genes_keep

id_genes_keep <- union(id_genes_keep, gKO)
countMatrix_filter <- countMatrix_QCcells[id_genes_keep, , drop = FALSE]

# check the new dimension
dim(countMatrix)
dim(countMatrix_filter)

# confirm the number of positive cells for the KO gene and total counts
rowSums(countMatrix_filter != 0)[gKO]
rowSums(countMatrix_filter)[gKO]

# makeNetworks expects a dense matrix
countMatrix_filter <- as.matrix(countMatrix_filter)

# run the simulation ------------------------------------------------------
set.seed(2144)
WT <- scTenifoldNet::makeNetworks(X = countMatrix_filter, q = nc_q, nNet = nc_nNet, nCells = nc_nCells, scaleScores = nc_scaleScores, symmetric = nc_symmetric, nComp = nc_nComp, nCores = nCores)
print("makeNetworks done")

# Tensor decomposition
set.seed(2144)
WT <- scTenifoldNet::tensorDecomposition(xList = WT, K = td_K, maxError = td_maxError, maxIter = td_maxIter, nDecimal = td_nDecimal)
print("tensorDecomposition done")

# Performing knockout
WT <- WT$X
WT <- strictDirection(WT, lambda = nc_lambda)
WT <- as.matrix(WT)
diag(WT) <- 0
WT <- t(WT)
KO <- WT
KO[gKO,] <- 0
print("KO done")

# Manifold alignment
MA <- manifoldAlignment(WT, KO, d = ma_nDim, nCores = nCores)
print("manifoldAlignment done")

# Differential regulation
DR <- dRegulation(MA, gKO)
print("dRegulation done")

# Preparing output
outputList <- list()
outputList$tensorNetworks$WT <- Matrix(WT)
outputList$tensorNetworks$KO <- Matrix(KO)
outputList$manifoldAlignment <- MA
outputList$diffRegulation <- DR
saveRDS(outputList,paste0("../../out/R45_pixi_renv/object/04_out_scTenifoldKnk_IMM_",subset_id,"_KO_",gKO,".rds"))
