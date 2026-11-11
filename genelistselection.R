BiocManager::install("GO.db")
BiocManager::install("AnnotationDbi")
BiocManager::install("org.Hs.eg.db")
install.packages("writexl")

library(GO.db)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(writexl)

go_terms <- keys(GOTERM)


# Search for GO terms containing 'dopamine' or 'dopaminergic'
search_terms <- c("histamine", "histaminergic")
matching_go_terms <- unique(unlist(lapply(search_terms, function(term) {
  c(go_terms[grepl(term, Term(go_terms)) & Ontology(go_terms) == "BP"],
    go_terms[grepl(term, tolower(Term(go_terms))) & Ontology(go_terms) == "BP"])
})))

# Create an empty data.frame to store the results
result_df <- data.frame(GO_ID = character(),
                        GO_Term = character(),
                        Associated_Genes = character(),
                        stringsAsFactors = FALSE)

# Create an empty list to store all associated genes
all_genes <- list()

# Retrieve genes associated with the matching GO terms
for (go_id in matching_go_terms) {
  tryCatch({
    genes <- unique(na.omit(unlist(as.list(AnnotationDbi::select(org.Hs.eg.db, keys = go_id, keytype = "GO", columns = "SYMBOL")$SYMBOL))))
    
    if (length(genes) > 0) {
      go_name <- Term(GOTERM)[go_id]
      associated_genes <- paste(genes, collapse = ", ")
      
      # Add the result to the data.frame
      result_df <- rbind(result_df, data.frame(GO_ID = go_id,
                                               GO_Term = go_name,
                                               Associated_Genes = associated_genes,
                                               stringsAsFactors = FALSE))
      
      # Add the associated genes to the list
      all_genes <- c(all_genes, genes)
    }
  }, error = function(e) {
    cat("GO term", go_id, "not found in org.Hs.eg.db. Skipping...\n")
  })
}

# Remove duplicated genes from the list
all_genes <- unique(unlist(all_genes))

# Save the result data.frame as an Excel file
write_xlsx(result_df, "histamine_go_terms.xlsx")
write_xlsx(as.data.frame(all_genes), "histamine_genes.xlsx")
