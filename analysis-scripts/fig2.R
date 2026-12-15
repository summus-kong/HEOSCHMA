# =============================================================================
# Figure 2 - chromatin state (regulon) composition
#
# Panels:
#   - UMAP of the chromatin states (regulon_types)
#   - group assignment and distance feature plot
#   - percentage of each state within its functional group
#
# Input: ./2026back_up/regulon_peaks_umap.rds from the peak/state analysis
# =============================================================================

library(Seurat)
library(tidyverse)

regulons <- readRDS("./2026back_up/regulon_peaks_umap.rds")

state_cols <- c("#D16053", "#FDB409", "green4", "sienna",
                "#31686E", "#4900FFFF", "hotpink", "#EF4E22")

# -- UMAP of the chromatin states ---------------------------------------------
DimPlot(regulons, label = TRUE, group.by = "regulon_types",
        cols = c("lightgrey", state_cols))

# -- Group assignment and distance --------------------------------------------
DimPlot(regulons, label = FALSE, group.by = "groups",
        cols = c("purple", "red", "green4", "lightgrey")) +
  FeaturePlot(subset(regulons, distance != -Inf), "distance",
              cols = c("#fdfdfe", "#cecdca", "#6f6e6c", "#0f090a"))

# -- State composition per functional group -----------------------------------
state_group <- c(C1 = "act promoter", C2 = "act promoter", C3 = "act promoter",
                 C4 = "act promoter", C5 = "act enhancer", C6 = "act enhancer",
                 C7 = "act enhancer", C8 = "biv promoter")

state_df <- as.data.frame(table(regulons$regulon_types), stringsAsFactors = FALSE)
state_df$group <- state_group[state_df$Var1]

state_df <- state_df %>%
  group_by(group) %>%
  mutate(percentage = Freq / sum(Freq) * 100)

p_state_bar <- ggplot(state_df, aes(group, percentage, fill = reorder(Var1, -percentage))) +
  geom_bar(stat = "identity", width = 0.7, colour = "black")
print(p_state_bar)
