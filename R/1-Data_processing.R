################################################################################
# Name: 1-Data_processing.R
# Author: Frédéric Lozes-Méléro
# Contact: frederic.l.lozes-melero@helsinki.fi
# Aim: Script for data processing
################################################################################

library(ape)
library(phytools)
library(readxl)
library(plyr)
library(dplyr)
library(phangorn)
library(tidyverse)

## Load Lemurs tree from Upham et al. (2019) -----------------------------------
#tree <-read.nexus("Data/Tree/Strepsirrhini_Upham.nex")
## Cleaning tip labels to keep only species names ------------------------------
tree[["tip.label"]] <- sub("^([^_]+_[^_]+).*", "\\1", tree[["tip.label"]])

## Load Lemurs tree from Herrera & Dávalos (2016) ------------------------------
tree <-read.nexus("Data/Tree/Strepsirrhini_Herrera&Davalos.nex")


plot(tree, cex=.4)
nodelabels()


## Removing synonyms — Microcebus taxonomic revision Van Elst et al. (2024) ----
tree <- drop.tip(tree, c("Microcebus_bongolavensis", 
                                       "Microcebus_marohita", 
                                       "Microcebus_mittermeieri"))


## Loading Strep. bodyMass -----------------------------------------------------
Strep_trait <- read_csv(file = "./Data/Strepsirrhini_bodymass.csv")

## CLeaning Body mass database--------------------------------------------------
Strep_trait <- Strep_trait %>%
  mutate(`AdultBodyMass(g)` = na_if(`AdultBodyMass(g)`, -999)) # -999 —> NA 


## Bis- Removing synonyms — Microcebus Van Elst et al. (2024) ------------------
Strep_trait <- Strep_trait %>%
  filter(!Species %in% c("Microcebus_bongolavensis",
                         "Microcebus_marohita",
                         "Microcebus_mittermeieri"))

## Correcting species names to match the phylogenetic tree ---------------------
setdiff(tree$tip.label, Strep_trait$Species) # Species in the tree but not in the dataset
setdiff(Strep_trait$Species, tree$tip.label) # Species in the dataset but not in the tree

Strep_trait <- Strep_trait %>%
  mutate(Species = recode(Species,
    "Microcebus_danfossorum" = "Microcebus_danfossi",
    "Lepilemur_tymerlachsonorum" = "Lepilemur_tymerlachsoni"))


## Cleaning Strep matrix -------------------------------------------------------
Strep_trait <- Strep_trait %>%
  filter(Species %in% tree$tip.label)
tree <- drop.tip(tree, setdiff(tree$tip.label, Strep_trait$Species))


tree <- force.ultrametric(tree, method = "extend")
is.ultrametric(tree)

## Saving for other R scripts --------------------------------------------------
save(tree, Strep_trait, file = "Data/Lemurs/Lemurs_data_cleaned.RData")

## Exporting cleaned tree for lather analysis analysis -------------------------
#write.nexus(tree, file = "Data/Strep_tree.nex")

## References------------------------------------------------------------------- 
#Upham, N.S., Esselstyn, J.A. & Jetz, W. (2019) Inferring the mammal tree: Species-level sets of phylogenies for questions in ecology, evolution, and conservation. PLOS Biology, 17, e3000494.
#Van Elst, T., Sgarlata, G.M., Schüßler, D., Tiley, G.P., Poelstra, J.W., Scheumann, M., et al. (2024) Integrative taxonomy clarifies the evolution of a cryptic primate clade. Nature Ecology & Evolution, 9, 57–72.

