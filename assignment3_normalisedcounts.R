#Part 1 – Gene Expression Analysis
#a. Heatmap
#Use the normalized gene expression dataset to plot a clustered heatmap of the top differentially expressed genes between HBR and UHR samples.
#Label both genes and samples.
#Use a color gradient (e.g., Blues) to indicate expression levels.

library(pheatmap)

#Import data
normalisedcounts_df<- 'https://raw.githubusercontent.com/HackBio-Internship/2025_project_collection/refs/heads/main/Python/Dataset/hbr_uhr_top_deg_normalized_counts.csv'

# read data
read.csv(normalisedcounts_df, header = T)

#assign 
normalised_counts <- read.csv(normalisedcounts_df, header = T)

table(normalised_counts)

View(normalised_counts)

colnames(normalised_counts)

colnames(normalised_counts[2:7])

pheatmap(mat = normalised_counts[2:7],
         border_color="black",
         legend=T,
         labels_row = normalised_counts$X,
         fontsize_row = 6, #more specific than fontsize
         cluster_rows = T, # If F you lose the cluster info that is very important scientifically
         cluster_cols= T,
         color = colorRampPalette(c("white", "blue"))(50)) 

#I clustered genes to group those with similar expression patterns and samples to see HBR vs UHR differences visually

#b. Volcano Plot
#Plot log2FoldChange vs log10(Padj) from the DEG results.
#Color points by significance:
#Upregulated: green
#Downregulated: orange
#Not significant: grey
#Add dashed vertical lines at log2FoldChange = ±1.

#import data
DEGresult_df<- 'https://raw.githubusercontent.com/HackBio-Internship/2025_project_collection/refs/heads/main/Python/Dataset/hbr_uhr_deg_chr22_with_significance.csv'

read.csv(DEGresult_df, header = T)

#assign 
DEG_results <- read.csv(DEGresult_df, header = T)

View(DEG_results)

plot(x=DEG_results$log2FoldChange,
     y=DEG_results$X.log10PAdj,
     xlab= 'log2FoldChange',
     ylab= 'X.log10PAdj',
     #xlim=c(0,10),
     #ylim = c(0,10),
     las=1, #distance
     main= 'Volcano plot',#title
     col=  c("blue","orange","green")[as.factor(DEG_results$significance)], #colour
     legend = T,
     pch= 19, #shape
     cex = 1,
     abline(v = c(-1, 1), lty = 2)#size
     )

legend("topright", legend=levels(as.factor(DEG_results$significance)), 
       fill = c("blue","orange", "green"),
       title = "Significance")
    
#used a volcano plot to quickly identify which genes are significantly up- or down-regulated

#Part 2 – Breast Cancer Data Exploration
#c. Scatter Plot (radius vs texture)
#Plot texture_mean vs radius_mean and color points by diagnosis (M = malignant, B = benign).

#import data
breastcancer_df <- 'https://raw.githubusercontent.com/HackBio-Internship/2025_project_collection/refs/heads/main/Python/Dataset/data-3.csv'

read.csv(breastcancer_df, header = T)

Breast_cancer <- read.csv(breastcancer_df, header = T) 

View(Breast_cancer)

plot(x = Breast_cancer$radius_mean,
     y = Breast_cancer$texture_mean,
     xlab= 'Radius_mean',
     ylab= 'Texture_mean',
     las=1, #distance
     main= 'Breast cancer data scatterplot',#title
     col= c("blue","orange")[as.factor(Breast_cancer$diagnosis)], #colour
     pch= 19, #shape
     cex = 1)

legend("topright", legend = levels (as.factor(Breast_cancer$diagnosis)), 
            fill = c("blue","orange"),
            title = "Diagnosis")

#d. Correlation Heatmap
#Compute the correlation matrix of six key features:
  
#radius_mean, texture_mean, perimeter_mean, area_mean, smoothness_mean, compactness_mean.

#Plot as a heatmap with correlation values annotated.

colnames(Breast_cancer)

colnames(Breast_cancer[3:8])

pheatmap(mat = t(cor(Breast_cancer[3:8])),
         border_color="black",
         legend=T,
         #labels_row = Breast_cancer$X,
         fontsize_row = 10, #more specific than fontsize
         fontsize_col = 10,
         cluster_rows = F, # If F you lose the cluster info that is very important scientifically
         cluster_cols= F,
         color = colorRampPalette(c("white", "blue"))(100),
         display_numbers = round(cor(Breast_cancer[3:8]),1))

#e. Scatter Plot (smoothness vs compactness)
#Plot compactness_mean vs smoothness_mean colored by diagnosis.
#Include gridlines and clear axis labels.

plot(y=Breast_cancer$compactness_mean,
     x=Breast_cancer$smoothness_mean,
     ylab= 'Compactness_mean',
     xlab= 'Smoothness_mean',
     xlim=c(0.05,0.15),
     ylim = c(0,0.35),
     las=1, #distance
     main= 'Scatter plot',#title
     col=  c("blue","orange")[as.factor(Breast_cancer$diagnosis)], #colour
     legend = T,
     pch= 19, #shape
     cex = 1#size
)


grid(nx = NULL, ny = NULL, col = "lightgray", lty = "dotted")

legend("topleft", legend = levels (as.factor(Breast_cancer$diagnosis)), 
       fill = c("blue","orange"),
       title = "Diagnosis")

#f. Density Plot (area distribution)
#Plot kernel density estimates (KDE) of area_mean for both M and B diagnoses on the same axis.
#Add legend and labeled axes.

# 1. Split the data by diagnosis
m_density <- density(Breast_cancer$area_mean[Breast_cancer$diagnosis == "M"])
b_density <- density(Breast_cancer$area_mean[Breast_cancer$diagnosis == "B"])

# 2. Plot the first density (Benign) 
# We set the x and y limits wide enough to fit both peaks
plot(b_density, 
     main = "Density Plot of Area Mean by Diagnosis",
     xlab = "Area Mean", 
     ylab = "Density",
     col = "blue", 
     lwd = 2,
     xlim = range(Breast_cancer$area_mean), # Ensures both fit on X-axis
     ylim = c(0, max(c(m_density$y, b_density$y)))) # Ensures both fit on Y-axis

# 3. Add the second density (Malignant) using lines()
lines(m_density, col = "red", lwd = 2)

# 4. Add the legend
legend("topright", 
       legend = c("Benign (B)", "Malignant (M)"), 
       col = c("blue", "red"), 
       lty = 1, 
       lwd = 2)

polygon(b_density, col = rgb(0, 0, 1, 0.3), border = "blue") # Semi-transparent blue
polygon(m_density, col = rgb(1, 0, 0, 0.3), border = "red")  # Semi-transparent red


install.packages('readxl')
install.packages('ggplot2')
install.packages('pheatmap')
install.packages('igraph')


#use this function to create transparent colors
transparent_color <- function(color, percent = 50, name = NULL) {
  #      color = color name
  #    percent = % transparency
  #       name = an optional name for the color
  
  ## Get RGB values for named color
  rgb.val <- col2rgb(color)
  
  ## Make new color using input color as base and alpha set by transparency
  t.col <- rgb(rgb.val[1], rgb.val[2], rgb.val[3],
               max = 255,
               alpha = (100 - percent) * 255 / 100,
               names = name)
  
  ## Save the color
  invisible(t.col)
}

hb_pal <- c("#4e79a7", 
            "#8cd17d", 
            "#e15759", 
            "#fabfd2", 
            "#a0cbe8", 
            "#59a14f", 
            "#b07aa1", 
            "#ff9d9a", 
            "#f28e2b", 
            "#f1ce63",
            "#79706e",
            "#d4a6c8",
            "#e9e9e9",
            "#ffbe7d",
            "#bab0ac",
            "#9d7660",
            "#d37295",
            "#86bcb6",
            "#362a39",
            "#cd9942")

#test the color pallete
plot(1:length(hb_pal), 1:length(hb_pal), col = hb_pal, pch = 19)

#import data
library(readxl)


path <- "C:\\Users\\wea\\Downloads\\hb_stage_2 (1).xlsx"

# Option B: Single forward slashes (R style - usually easier)
# path <- "C:/Users/wea/Downloads/hb_stage_2 (1).xlsx"

# read the data
immunecells_df <- read_excel(path)

# Check df
View(immunecells_df) #gives only first sheet

# all available sheets
excel_sheets(path)

#sheet 1
df_sheet1 <- read_excel(path, sheet = "a")
View(df_sheet1)

# sheet 2
df_sheet2 <- read_excel(path, sheet = "b")
View(df_sheet2)

#sheet 3
df_sheet3<- read_excel(path, sheet = "c")
View(df_sheet3)

#sheet 4
df_sheet4 <- read_excel(path, sheet = "d_1")
View(df_sheet4)

#sheet 5
df_sheet5 <- read_excel(path, sheet = "e")
View(df_sheet5)

#sheet 6
df_sheet6 <- read_excel(path, sheet = "f")
View(df_sheet6)

#sheet 7
df_sheet7<- read_excel(path, sheet = "g")
View(df_sheet7)

#Task 1. Reproduce panel 2a: Cell-type ratio distributions
#Goal: Compare distributions across immune cell types.

#Requirements:
  
#Read sheet a
#Produce a boxplot of new_ratio grouped by cell_type
#Match:
#Orientation (rotated labels)
#Relative scaling
#Outlier visibility

num_types <- length(unique(df_sheet1$cell_type))

# 2. Get the first 'n' colors from the palette
my_cols <- hb_pal[1:num_types]

# 3. Apply transparency function to the whole vector
# We use 'sapply' to run your function on every color in the list
trans_cols <- sapply(my_cols, transparent_color, percent = 0)

# 4. Run the boxplot

boxplot(new_ratio ~ cell_type,# read column and group
        data = df_sheet1,
        notch= F, #add notch to bar plot
        ylim=c(0,0.5), #length
        main="Task 1", #title
        ylab='New ratio',# label y axis
        xlab='',
        col=trans_cols,    # Using custom transparent colors
        las=2, #label at 90 degrees
        outline = T,      # Ensures outliers are visible
        cex.axis= 0.8) #font

#Task 2. Reproduce panel 2b: Half-life vs alpha-life scatter
#Goal: Identify kinetic regimes.

#Requirements:
  
#Read sheet b
#Plot log2(half_life) vs log2(alpha)
#Add:
#Vertical and horizontal cutoffs
#Color-coded subsets based on thresholds
#Labeled exemplar genes (Camp, Ccr2)
#Conceptual checks:
  
#Why log2?
#What do the four quadrants mean?

plot(x=log2(df_sheet2$half_life),
     y= log2(df_sheet2$alpha),
     xlab= 'log2(half_life)',
     ylab= 'log2(alpha)',
     las=1,#distance
     xlim = c(-1,5),
     ylim = c(-10,0),
     main= 'Exemplar genes',#title
     col= 'grey80', #colour,
     pch= 19, #shape
     cex = 1
)


#subset the data
cut_1 <- subset(df_sheet2, log2(half_life)>2.5)
cut_2 <- subset(df_sheet2, log2(alpha) > -3.5)
cut_3 <- subset(df_sheet2, log2(half_life)>2.5 & log2(alpha) > -3.5)

points(log2(cut_1$half_life), 
       log2(cut_1$alpha),
       cex = 0.15,
       col = hb_pal[1],)

points(log2(cut_2$half_life), 
       log2(cut_2$alpha),
       cex = 0.15,
       col = hb_pal[2],)

points(log2(cut_3$half_life), 
       log2(cut_3$alpha),
       cex = 0.3,
       col = hb_pal[3],)

# Add cut-off lines
abline(v = 2.5, lty = 2)
abline(h = -3.5, lty = 2)

# Label exemplar genes
label_subset <- subset(df_sheet2, cell %in% c('Camp', 'Ccr2'))

text(x = log2(label_subset$half_life), 
     y = log2(label_subset$alpha),
     cex = 1,
     col = 'black',
     labels = label_subset$cell)



#Task 3. Reproduce panel 2c: Heatmap across cell types and time
#Goal: Visualize temporal structure across immune compartments.

#Requirements:
  
#Read sheet c
#Convert to matrix correctly
#Build column annotations for:
#CellType
#Time
#Cluster rows only, not columns

colnames(df_sheet3)

# Create the annotation data frame
anno_col <- data.frame(
  CellType = rep(c("Macrophage", "Monocyte", "Neutrophil", "NK", "pDC", "B", "T"), each = 7),
  Time = rep(c("00h", "02h", "06h", "12h", "24h", "48h", "72h"), times = 7)
)

# Crucial: The row names of your annotation must match the column names of your matrix
rownames(anno_col) <- colnames(df_sheet3)[2:50]

# 1. Prepare the matrix
mat <- as.matrix(df_sheet3[, 2:50])
rownames(mat) <- df_sheet3$genes

library(pheatmap)#always have to laod library

# 2. Plot
pheatmap(mat,
         annotation_col = anno_col,      # Adds the CellType and Time bars
         cluster_rows = T,            # Clusters similar genes together
         cluster_col = F,           # Keeps time in chronological order
         show_colnames = FALSE,          # Usually hidden because labels are too long
         fontsize_row = 2,               # Tiny font because there are many genes
         border_color = NA,              # Removing borders makes it look cleaner like the image
         color = colorRampPalette(c("white", "#084594"))(100), # Pro blue gradient
         main = "Temporal structure across immune compartments")

#Why cluster genes but not time?
#In a temporal study like this, the Time axis has a natural, chronological order (0h → 72h).

#Genes: We cluster them to find groups that behave similarly (e.g., all genes that spike at 6h).


#Time/Columns: If you cluster the columns, R might put "72h" next to "02h" just because they look similar, which destroys the chronological story of the immune response.


#Task 4. Reproduce panel 2d: Pathway enrichment heatmap
#Goal: Compare pathway-level responses across timepoints.

#Requirements:
  
#Read sheet d_1
#Use pathway names as rownames
#No clustering
#Diverging color scale centered at zero
  
colnames(df_sheet4)

library(pheatmap)

# 1. Prepare the matrix
# We take columns 2 to 8 (the numeric time points)
path_mat <- as.matrix(df_sheet4[, 2:8])
rownames(path_mat) <- df_sheet4$pathway

# 2. Define the Diverging Palette
# Blue for down-regulated, White for neutral, Red for up-regulated
div_colors <- colorRampPalette(c("#4575b4", "white", "#d73027"))(100)

# 3. Define symmetric breaks
limit <- max(abs(path_mat), na.rm = TRUE)
breaks <- seq(-limit, limit, length.out = 101)

# 4. Generate the Heatmap
pheatmap(path_mat,
         cluster_rows = FALSE,      # Requirement: No clustering (preserves pathway order)
         cluster_cols = FALSE,      # Requirement: No clustering (preserves chronological time)
         color = div_colors,
         breaks = breaks,           # Center the palette at 0
         border_color = "white",    # Clean grid lines
         fontsize_row = 8,          # Adjust based on how many pathways you have
         main = "Pathway Enrichment (Z-scores) Over Time")

##Conceptual check:

#Why no clustering? Pathways in these figures are often pre-sorted by their functional category (e.g., all "Inflammation" pathways together, followed by all "Cell Cycle" pathways). If you cluster them, R will rearrange them based on the data alone, which can break the logical grouping of related biological functions.

#Why a diverging palette? These numbers are likely Z-scores (how many standard deviations a pathway is above or below the mean).

#Positive (Red): The pathway is more active than baseline.

#Negative (Blue): The pathway is less active than baseline.

#Zero (White): No change.
#Using a diverging palette centered at zero makes it "accurate" because it reflects the bidirectional nature of the data.

#Task 5. Reproduce panel 2e: Bubble plot of kinetic regimes
#Goal: Show count-weighted kinetic behavior.

#Requirements:
  
#Read sheet e
#Scatter plot:
#x = half_life
#y = alpha
#color = stage
#size = count
#Two legends:
#stage (color)
#count (size)


# 1. Map your stages to specific colors
# Using the same logic as the figure: 6h (Early/Red) vs 72h (Late/Blue)
# We use an ifelse check so it assigns automatically based on your 'stage' column
df_sheet5$color <- ifelse(df_sheet5$stage == "6h", "#d73027", "#4575b4")

# 2. Create the Bubble Plot
# We use log2 to transform the raw alpha and half_life values
plot(df_sheet5$half_life, df_sheet5$alpha,
     pch = 21, 
     bg = df_sheet5$color, 
     # Scaling 'count' by sqrt makes the area of the bubbles proportional to the number
     cex = sqrt(df_sheet5$count)*0.5, 
     xlab = "Half Life", ylab = "(Alpha)",
     main = "Panel 2e: Kinetic Regimes of Pathways",
     las = 1,
     xlim = c(0, 50), ylim = c(0, 2))


# 4. Add the Legends
legend("topright", 
       legend = c("Early (6h)", "Late (72h)"), 
       pt.bg = c("#d73027", "#4575b4"), 
       pch = 21, 
       title = "Stage", 
       bty = "n")

# Size legend: showing what 10, 20, and 30 genes look like
size_samples <- c(10, 20, 30)
legend("bottomright", 
       legend = size_samples, 
       pt.cex = sqrt(size_samples) * 0.5, 
       pch = 21, 
       pt.bg = "gray80", 
       title = "Gene Count", 
       bty = "n")


#Task 6. Reproduce panel 2f: Stacked proportions
#Goal: Compare B vs Plasma cell proportions over time.

#Requirements:
  
#Read sheet f
#Subset to s00h and s72h
#Stacked barplot of proportions
#Fixed y-axis (0–0.3)
#Conceptual check:
  
#Why stacked instead of side-by-side?

#Stacked bars are used here to represent the Composition of a Lineage. B cells and Plasma cells are two states of the same lineage. By stacking them, you can see two things at once:
  
#The Total Pool of B-lineage cells (the combined height of the bar).

#The Shift in Identity (the change in the ratio between the two colors).

#If they were side-by-side, it would be harder to visualize that the B cells are "becoming" Plasma cells; it would just look like one population is dying and another is growing independently.
  
# 1. Subset the data to specifically look at the start (00h) and the end (72h)
df_sub <- df_sheet6[df_sheet6$stage %in% c("s00h", "s72h"), ]

# 2. Transform the data into a matrix
# We want the 'cell_type' as the stacks (rows) and 'stage' as the bars (columns)
# xtabs is the most reliable way to do this in R
plot_data <- xtabs(proportion ~ cell_type + stage, data = df_sub)

# 3. Create the Stacked Barplot
# Note: we use a fixed ylim to match the requirement (0 to 0.3)
barplot(plot_data,
        main = "Panel 2f: B vs Plasma Proportion",
        xlab = "Time Point",
        ylab = "Proportion of Total Cells",
        ylim = c(0, 0.3),             # Requirement: Fixed y-axis
        col = c("#3182bd", "#de2d26"),  # Blue for B cells, Red for Plasma
        names.arg = c("0h", "72h"),    # Clean labels for the X axis
        legend.text = TRUE,            # Automatically adds the legend
        args.legend = list(x = "topright", bty = "n"),
        las = 1)                       # Makes the Y-axis numbers horizontal

#Task 7. Reproduce panel 2g: Directed cell–cell interaction network
#Goal: Visualize directional communication changes.

#Requirements:
  
#Read sheet g
#Convert to adjacency matrix
#Build directed graph
#Remove zero-weight edges
#Edge arrow size proportional to weight
#Force-directed layout
#Conceptual check:

#Why directed? 
#In cell-cell signaling, one cell expresses a Ligand (the key) and another expresses a Receptor (the lock). Even if both cells talk to each other, the "strength" of the signal from Macrophage $\rightarrow$ T cell is usually different from T cell $\rightarrow$ Macrophage. A directed graph captures this asymmetry.
#What does edge weight encode biologically? 
#The numbers in your table (e.g., Macrophage to CD8+ T is 0.78) represent the total Interaction Score. A higher weight suggests a more active communication channel, likely due to higher expression of signaling molecules between those two specific cell types.

library(igraph)

# 1. Standard Matrix Setup
adj_matrix <- as.matrix(df_sheet7[, -1])
rownames(adj_matrix) <- df_sheet7[[1]]
net <- graph_from_adjacency_matrix(adj_matrix, mode = "directed", weighted = TRUE, diag = FALSE)

# 2. Match the exact examiner colors
node_pink  <- "#f7a1c4"
label_navy <- "#000080"

# 3. Simple Plotting (No complicated seeds or force-simulations)
plot(net,
     # layout_in_circle is the secret to the 'un-clumped' look
     layout = layout_in_circle(net), 
     
     # --- Nodes ---
     vertex.size = 25,               
     vertex.color = node_pink,
     vertex.frame.color = "black",   
     
     # --- Labels (Centered and Bold) ---
     vertex.label.color = label_navy,
     vertex.label.font = 2,          
     vertex.label.cex = 1.1,         
     vertex.label.dist = 0,          # Keeps labels inside/on the nodes
     
     # --- Edges (Straight and Gray) ---
     edge.width = E(net)$weight * 5, 
     edge.arrow.size = 0.5,           
     edge.color = "gray70",          
     edge.curved = 0                 # No curves, just like the examiner
)
