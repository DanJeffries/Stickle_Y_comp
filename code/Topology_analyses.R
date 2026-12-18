### CODE SUGGESTIONS FROM GEMINI (Gemini 1.5 Flash) ###

install.packages("treespace")
install.packages("patchwork")


library(treespace)
library(adegenet)
library(ggplot2)
library(tidyr)
library(patchwork)
library(dplyr)
library(phangorn)

setwd("/Users/dj20y461/Data_temp/Stickleback/Stickle_Y_comp/plots/Tree_topology_weighting")

# Load the NEXUS file
raw_trees <- read.nexus("~/Downloads/best_trees_MASKED_100kb.nexus")

# Check that it loaded correctly
class(raw_trees) # Should return "multiPhylo"
print(length(raw_trees))

# Pre-processing: treespace requires trees to have the same tips
# If some windows failed and have fewer tips, you must filter them out
num_tips <- sapply(raw_trees, function(x) length(x$tip.label))
trees <- raw_trees[num_tips == max(num_tips)]

# Rooting all trees in the list by an outgroup - required for treespace (picked random female)

Ga_outgroup_samples <- c("A02a_F_chr12", "A02_F_chr12", "A03a_F_chr12", "A01a_F_chr12")

rooted_trees <- lapply(trees, function(x) root(x, outgroup = "A02a_F_chr12", resolve.root = TRUE))
class(rooted_trees) <- "multiPhylo"

# check all are rooted
all(sapply(rooted_trees, is.rooted))

# Subsample for speed/memory if needed during testing
#set.seed(123)
#working_trees <- rooted_trees[sample(1:length(rooted_trees), 1000)]

## test plot a tree
par(mfrow=c(1,1))
plot(rooted_trees[[100]])

######## RUN TREESPACE ###########
##################################

## treespace allows you to weight the importance of the placement of certain clades. 
## Here we care about where the Y clade is placed within the X clades. We also do not
## care about the positions of or within the outgroup. So I will experiment with weighting 
## these parts of the tree. 

outgroup <- c("A01a_F_chr12", "A02a_F_chr12", "A03a_F_chr12","A02_F_chr12")

Yseqs <- c("GwM14_2_M_chr12", "GwM10a_6_M_chr12", "GwM5a_3_M_chr12", "GwM2a_6_M_chr12", "GwM6a_3_M_chr12",
           "GwM9a_5_M_chr12", "GwM4a_6_M_chr12", "GwM16_6_M_chr12", "GwM17_5_M_chr12", "GwM1a_3_M_chr12",
           "GwM7a_5_M_chr12", "GwM8a_6_M_chr12", "GwM15_4_M_chr12", "GwM11a_5_M_chr12", "GwM12_2_M_chr12")


res_emphasiseY <- treespace(rooted_trees, 
                            nf = 4,
                            method = "treeVec", 
                            lambda = 0.5, 
                            processors = 4,
                            emphasise.tips = Yseqs)



# 1. Extract the eigenvalues from your treespace result
eig_values <- res_emphasiseY$pco$eig

# 2. Calculate the percentage of variation explained
# We only care about the positive eigenvalues
percent_var <- (eig_values / sum(eig_values[eig_values > 0])) * 100

# 3. Create a barplot for the first 10 PCs
barplot(percent_var[1:10], 
        names.arg = paste0("PC", 1:10), 
        las = 2, 
        col = "steelblue", 
        ylab = "% Variation Explained", 
        main = "Scree Plot of Tree Space")

percent_var[1:2]

## PCs 1 and 2 contain ~37% and 12% of the variation respectively. The others are all similarly low
par(mfrow=c(1,1))
groves <- findGroves(res_emphasiseY,
                     clustering = "ward.D")
## used a cutoff of 2000 for MASKED_100kb trees with "ward.D" clustering


# View the MDS plot
plotGroves(res_emphasiseY$pco, 
           lab.show = FALSE, 
           main = "Tree Space of 1000 1kb chr19 Windows",
           xax = 1,
           yax = 2)

### Find the main clusters of trees
# View the MDS plot

pdf("groves_clustering.pdf", 
    width = 80 / 25.4, 
    height = 80/25.4,
    pointsize = 11)

par(mar = c(3, 3, 1, 0.5), mgp = c(1.8, 0.5, 0))

plotGroves(groves, 
           type = 'ellipse',
           lab.show = F, 
           main = "Tree Space of 1000 1kb chr19 Windows",
           xax = 1,
           yax = 2,
           lab.optim,
           point.cex = 0.5,
           ppoints.pch = 16)

dev.off()

### Plotting genomic position on the PCA
#   I want to check whether the S12_4 topologies cluster together in the PCA

# Define your region of interest (e.g., from 10Mb to 12Mb)
roi_start <- 15296500
roi_end   <- 17213500 

# Get the coordinates and positions
pca_coords <- res_emphasiseY$pco$li
positions <- as.numeric(names(groves$groups))

# Create the base gradient (e.g., Grey to represent the background)
# Or use the yellow-red-purple gradient from before
rbPal <- colorRampPalette(c('turquoise', 'seagreen', 'royalblue'))
plot_cols <- rbPal(100)[as.numeric(cut(positions, breaks = 100))]

# Override: Identify points in the ROI and turn them a bright color (e.g., "cyan" or "gold")
roi_indices <- which(positions >= roi_start & positions <= roi_end)
plot_cols[roi_indices] <- "black" # Highlight color

# To make the ROI stand out, we can also change the point size (cex)
plot_cex <- rep(0.6, length(positions))
plot_cex[roi_indices] <- 1.5 # Make ROI points larger

PC_A = 1
PC_B = 2

pdf("coloured_PCA.pdf", 
    width = 80 / 25.4, 
    height = 80/25.4,
    pointsize = 11)
# Plot the background points

# Try these tighter margins:
# Bottom: 3, Left: 3, Top: 1, Right: 0.5
par(mar = c(3, 3, 1, 0.5), mgp = c(1.8, 0.5, 0))

plot(pca_coords[-roi_indices, PC_A], pca_coords[-roi_indices, PC_B], 
     col = alpha(plot_cols[-roi_indices], 0.4),
     pch = 19, cex = 1, 
     xlab = paste('PC', PC_A, sep = " "), 
     ylab = paste('PC',PC_B,sep = " "),
     main = "Tree Space: Highlighting Region of Interest",
     xlim = range(pca_coords[,PC_A]), ylim = range(pca_coords[,PC_B]))

# Add the ROI points on top
points(pca_coords[roi_indices, PC_A], pca_coords[roi_indices, PC_B], 
       col = alpha("black", 0.5), pch = 19, cex = 1.2)

# Add a legend
legend("topright", 
       legend = c("Start of Chr", "Middle of Chr", "End of Chr", "S12_4"), 
       col = c('turquoise', 'seagreen', 'royalblue', "black"), 
       pch = 19)

dev.off()

# Find the 'median' tree for each cluster
# This is the tree that is mathematically most central to that cluster
rep_trees <- medTree(rooted_trees, groups = groves$groups)
names(rep_trees)

## get the first median of each cluster
med.trees <- lapply(rep_trees, function(e) ladderize(e$trees[[1]]))

## plot trees (has to be an oversized plot to fit them into one line)
pdf("Cluster_rep_trees.pdf", 
    width = 200 / 25.4, 
    height = 60/25.4,
    pointsize = 11)

par(mfrow=c(1,7))

for(i in 1:length(med.trees)) plot(med.trees[[i]], main=paste("cluster",i),use.edge.length=T)

dev.off()

## plot trees without edge lengths to better see topologies
pdf("Cluster_rep_trees_no_edge_lengths.pdf", 
    width = 200 / 25.4, 
    height = 60/25.4,
    pointsize = 11)

par(mfrow=c(1,7))

for(i in 1:length(med.trees)) plot(med.trees[[i]], main=paste("cluster",i),use.edge.length=F)

dev.off()

## take a closer look at some trees if needed
par(mfrow=c(1,3))
plot(med.trees[[2]], main=paste("cluster",2),use.edge.length=FALSE, cex = 1)
plot(med.trees[[4]], main=paste("cluster",4),use.edge.length=FALSE, cex = 1)
plot(med.trees[[5]], main=paste("cluster",5),use.edge.length=FALSE, cex = 1)

## highlight the differences between a pair of median trees
plotTreeDiff(med.trees[[2]],med.trees[[4]])


### Plotting topology proportions along the genome

# Create a sorted data frame of positions and their clusters
df_map <- data.frame(
  pos = as.numeric(names(groves$groups)),
  cluster = as.factor(groves$groups)
)
df_map <- df_map[order(df_map$pos), ]

# Define window size (e.g., look at 50 consecutive tree-windows at a time)
frame_size <- 50
step_size <- 10
indices <- seq(1, (nrow(df_map) - frame_size), by = step_size)

# Calculate proportions for each cluster
num_clusters <- length(levels(df_map$cluster))
prop_matrix <- matrix(NA, nrow = length(indices), ncol = num_clusters)

for(i in 1:length(indices)) {
  sub_grp <- df_map$cluster[indices[i]:(indices[i] + frame_size)]
  prop_matrix[i, ] <- table(factor(sub_grp, levels = 1:num_clusters)) / frame_size
}

# Create a data frame for plotting
plot_data <- data.frame(
  pos = df_map$pos[indices + (frame_size/2)], # Midpoint of the frame
  prop_matrix
)
colnames(plot_data)[2:(num_clusters+1)] <- paste0("Cluster", 1:num_clusters)


# Reshape data for ggplot
plot_long <- pivot_longer(plot_data, cols = starts_with("Cluster"), 
                          names_to = "Topology", values_to = "Proportion")

# Plot

par(mfrow = c(1, 1))

topology_landscape <- ggplot(plot_long, aes(x = pos / 1e6, y = Proportion, fill = Topology)) +
                      geom_area(alpha = 0.8, size = 0.2, colour = "white") +
                      theme_minimal() +
                      geom_vline(xintercept = c(6.2355005, 12.0455005, 15.2965005, 17.2135005, 21.4005005, 24.5345005), 
                                 linetype = "dashed", 
                                 color = "black", 
                                 linewidth = 0.5) +
                      labs(x = "Position on Chromosome (Mb)", y = "Relative Proportion",
                           title = "Topological Landscape") +
                      scale_fill_brewer(palette = "Set3") # Or use your own color vector

print(topology_landscape)

ggsave(
  filename = "Topology_landscape.pdf", 
  plot = topology_landscape,
  width = 80, 
  height = 30, 
  units = "mm", 
  dpi = 300
)

### Summarise relative proportions by section
#   The landscape plot is too complex to easily see differences in topology composition among strata
#   so next I will summarise the relative topology frequencies per stratum

# define stratum boundaries
boundaries <- c(0, 6.2355005, 12.0455005, 15.2965005, 17.2135005, 21.4005005, 24.5345005)

# 2. Assign sections to your data
df_map$Section <- cut(df_map$pos / 1e6, breaks = boundaries, include.lowest = TRUE, labels = FALSE)

# 3. Calculate proportions and rect coordinates
plot_data <- df_map %>%
  group_by(Section, cluster) %>%
  tally() %>%
  group_by(Section) %>%
  mutate(
    # Width coordinates (physical distance)
    xmin = boundaries[Section],
    xmax = boundaries[Section + 1],
    # Height coordinates (relative proportion)
    prop = n / sum(n),
    ymax = cumsum(prop),
    ymin = ymax - prop
  ) %>%
  ungroup()

# 4. Plot using geom_rect
top_summ  <-  ggplot(plot_data) +
              geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = cluster),
                        color = "white", size = 0.2) +
              theme_minimal() +
              labs(title = "Physically Representative Topological Landscape",
                   x = "Position on Chromosome (Mb)",
                   y = "Relative Proportion of Clusters",
                   fill = "Topology") +
              scale_fill_brewer(palette = "Set3") +
              # Add the original dashed lines for clarity
              geom_vline(xintercept = boundaries, linetype = "dashed", alpha = 0.5) +
              scale_x_continuous(breaks = boundaries) +
              theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
              theme_bw(base_size = 10)

ggsave(
  filename = "Stratum_topology_summary.pdf", 
  plot = top_summ,
  width = 80, 
  height = 30, 
  units = "mm", 
  dpi = 300
)

### Testing the significance of the difference between S12_4 and the rest of S12_2
#   Here I will do a permutation test - I will select regions of the same size as S12_4 (1.9Mb) from the S12_2 (both sides combined)
#   I will then test whether the average tree distance between 1000 of such randomly sampled regions is higher than the 
#   average tree distance between S12_4 and S12_2. 

# 1. Convert the distance object to a matrix for easy indexing
dist_matrix <- as.matrix(res_emphasiseY$D)

# 2. Get the tree coordinates from the names (converting from character to numeric)
# Assuming the tree names are the base-pair start positions
tree_coords <- as.numeric(colnames(dist_matrix))
tree_coords

# 3. Create a metadata data frame
tree_metadata <- data.frame(
  coord = tree_coords,
  region = "Background" # Default value
)

# 4. Assign labels based on your MB ranges
# S12_2L: 12.0455 - 15.2965 Mb
tree_metadata$region[tree_coords >= 12045500 & tree_coords < (15296500-100000)] <- "S12_2L"

# S12_4: 15.2965 - 17.2135 Mb
tree_metadata$region[tree_coords >= 15296500 & tree_coords < (17213500-100000)] <- "S12_4"

# S12_2R: 17.2135 - 21.4005 Mb
tree_metadata$region[tree_coords >= 17213500 & tree_coords < (21400500-100000)] <- "S12_2R"

# 5. Extract the specific indices for your test
idx_s12_4 <- which(tree_metadata$region == "S12_4")
idx_flank <- which(tree_metadata$region %in% c("S12_2L", "S12_2R"))

table(tree_metadata$region)

obs_dist <- median(dist_matrix[idx_s12_4, idx_flank])
print(paste("Observed Median Distance:", round(obs_dist, 4)))

######## Permutation test ###########
####################################

#Test design:

# Generate 1,000 Null Windows: Randomly sample 1,000 windows from $S12\_2
# For each window ($i$)
## Define the Reference: All $S12\_2$ trees minus those in window $i
## Calculate Null Dist ($i$): Distance between Window $i$ and that Reference.
## Calculate Obs Dist ($i$): Distance between S12_4 and that same Reference.
## Final Comparison: Compare the distribution of the 1,000 $Obs\_Dist$ values against the 1,000 $Null\_Dist$ values.

# 1. Setup
n_perms <- 1000
null_dists <- numeric(n_perms)
obs_dists  <- numeric(n_perms)
midpoints  <- numeric(n_perms)

# Define the sampling "Safe Zones" in bases
# Subtracting 100kb (100,000) from the end of each to account for window length
S12_2L_bounds <- c(12045500, 15296500 - 100000)
S12_2R_bounds <- c(17213500, 21400500 - 100000)

window_len <- 1917000

# Function to check if a window starting at 's' stays entirely within S12_2 (L or R)
is_valid_start <- function(s) {
  in_L <- (s >= S12_2L_bounds[1] & (s + window_len) <= S12_2L_bounds[2] + 100000)
  in_R <- (s >= S12_2R_bounds[1] & (s + window_len) <= S12_2R_bounds[2] + 100000)
  return(in_L | in_R)
}

set.seed(123)
count <- 1

## Note that I tried running the permutation tests using comparison of mean tree distances, however due to the presnce 
#  of the outlier cluster 3 and the distance of those few trees to the rest, the means were inflated. Thus we opted to use
#  medians as our measure of average, which are less affected by a few outlier distances. 

## calculating with the MEDIAN tree distances - to avoid effects of large topology differences. 
while(count <= n_perms) {
  # Pick a random start in S12_2 (L or R)
  if(runif(1) < 0.5) {
    rand_start <- runif(1, S12_2L_bounds[1], S12_2L_bounds[2])
  } else {
    rand_start <- runif(1, S12_2R_bounds[1], S12_2R_bounds[2])
  }
  
  if(is_valid_start(rand_start)) {
    rand_end <- rand_start + window_len
    idx_rand <- which(tree_metadata$coord >= rand_start & tree_metadata$coord < rand_end)
    
    if(length(idx_rand) > 0) {
      # Define the current reference by excluding the current null window
      idx_ref_current <- idx_flank[!(idx_flank %in% idx_rand)]
      
      # Calculate Null Distance (Window vs Reference)
      # Using median() to ignore the influence of scattered extreme topologies
      null_dists[count] <- median(dist_matrix[idx_rand, idx_ref_current])
      
      # Calculate Observed Distance (S12_4 vs THE EXACT SAME Reference)
      # Using median() ensures an apples-to-apples robust comparison
      obs_dists[count] <- median(dist_matrix[idx_s12_4, idx_ref_current])
      
      midpoints[count] <- (rand_start + rand_end) / 2
      count <- count + 1
    }
  }
}

# 2. Final P-Value calculation
# We compare the mean of our 1000 'fair' observed distances 
# against the distribution of null distances.
final_obs_dist <- median(obs_dists)
p_val <- sum(null_dists >= final_obs_dist) / n_perms


#### Plotting the Null and Observed distributions

# 1. Setup the PDF for your 80mm square layout
pdf("S12_4_Balanced_Permutation.pdf", width = 120/25.4, height = 40/25.4, pointsize = 1)
par(mfrow = c(1,1))
par(mar = c(3.5, 3.5, 2, 1), mgp = c(2, 0.6, 0), tcl = -0.3)

# 2. Determine the full range for the X-axis
x_range <- range(c(null_dists, obs_dists))

# 3. Plot the Null Distribution Histogram
h_null <- hist(null_dists, 
               breaks = 35, 
               col = rgb(0.5, 0.5, 0.5, 0.3), # Transparent grey
               border = "white",
               main = "Paired Permutation Test",
               xlab = "Mean Distance to Ref",
               ylab = "Frequency",
               xlim = x_range,
               cex.lab = 0.9, cex.axis = 0.8, cex.main = 1.0)

# 4. Add the Observed Distribution (as a density or shaded area)
# Using a contrasting color (e.g., your S12_4 cluster color)
h_obs <- hist(obs_dists, breaks = 35, plot = FALSE)
plot(h_obs, col = rgb(0.7, 0.1, 0.1, 0.5), # Transparent red/maroon
     border = NA, add = TRUE)

# 5. Add vertical lines for the means to show the central tendency
abline(v = median(null_dists), col = "grey40", lwd = 1.5, lty = 2)
abline(v = median(obs_dists), col = "firebrick", lwd = 1.5, lty = 1)

# 6. Annotate with the P-value
# The P-value is calculated based on the mean of the observed distribution
text(x = mean(obs_dists), 
     y = max(h_null$counts) * 0.85, 
     labels = paste0("S12_4 Observed\np = ", format.pval(p_val, digits = 3)), 
     pos = 2, col = "firebrick", cex = 0.8, font = 2)

legend("topleft", legend = c("Null (S12_2)", "Observed (S12_4)"),
       fill = c(rgb(0.5, 0.5, 0.5, 0.3), rgb(0.7, 0.1, 0.1, 0.5)),
       border = NA, bty = "n", cex = 0.7)

dev.off()


### Plot the windows used for the null distribution  
# Convert to Megabases for the plot

null_results <- data.frame(
  dist = null_dists,
  midpoint = midpoints,
  mb = midpoints / 1e6
)

obs_mb <- mean(c(15.2965005, 17.2135005)) # S12_4 Midpoint

pdf("Spatial_Null_Distribution.pdf", width = 120/25.4, height = 40/25.4, pointsize = 1)
par(mfrow = c(1,1))
par(mar = c(3.5, 3.5, 1, 1), mgp = c(2, 0.6, 0))

# 2. Create the empty plot frame
# Use the full range of your metadata coordinates for the X-axis
plot(NULL, xlim = range(tree_metadata$coord/1e6), 
     ylim = range(c(null_results$dist, obs_dist)),
     xlab = "Position (Mb)", ylab = "Distance to S12_2 Ref",
     main = "Spatial Distribution of Null Windows")

# 3. Plot the Null Windows as Horizontal Segments
# We calculate the start and end of each sampled window from its midpoint
half_win <- (1917000 / 2) / 1e6

segments(
  x0 = null_results$mb - half_win, # Start of window
  y0 = null_results$dist, 
  x1 = null_results$mb + half_win, # End of window
  y1 = null_results$dist,
  col = rgb(0.1, 0.1, 0.1, 0.1),    # Very transparent to see overlap
  lwd = 1
)

# 4. Highlight the Observed S12_4 Window
# Coordinates provided: 15.2965 to 17.2135 Mb
segments(
  x0 = 15.2965, y0 = obs_dist, 
  x1 = 17.2135, y1 = obs_dist, 
  col = "firebrick", lwd = 3
)

# 5. Add Reference Lines for the Background (S12_2)
# This helps identify which specific parts of the background are the "hump"
abline(v = c(12.0455, 15.2965), lty = 3, col = "grey60") # S12_2L
abline(v = c(17.2135, 21.4005), lty = 3, col = "grey60") # S12_2R
dev.off()



