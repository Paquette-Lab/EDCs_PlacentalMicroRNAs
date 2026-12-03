library(circlize)
library(dplyr)
library(RColorBrewer)

Dat <- read.csv("/Volumes/paquette_a/slapehn/EDCs_sncRNAs_CANDLE/Results/AllmiRNAs_052125.csv")

Dat <- Dat %>%
  ## arrange by sector (chemical class) and metabolite
  dplyr::arrange(EDC, Analysis) |> 
  ## convert sector to factor 
  dplyr::mutate(
    Sector = factor(EDC, levels = c("Phthalate", "PAH", "OPE", "AllEDC"))
  ) |>
  ## assign unique x_position within each sector based on metabolite order
  dplyr::mutate(
    x_position = ave(seq_along(Analysis), Sector, FUN = seq_along)
  ) 

shared_genes <- unique(Dat$miRNA[duplicated(Dat$miRNA)])

#### Initialize Plot ####
sector_counts <- table(Dat$Sector)
sector_widths <- as.numeric(sector_counts)

# Initialize circos layout with sector widths
circos.clear()
circos.par(gap.degree = 6)
circos.par(track.margin = c(0, 0))  # Reduce cell padding
circos.par(cell.padding = c(0.02, 0, 0.02, 0))
gap_size <- 1
sector_xlims <- cbind(rep(0, length(sector_counts)), 
                      sector_widths + gap_size)
circos.initialize(factors = names(sector_counts), 
                  xlim = sector_xlims)

#### TRACK 1 :: SECTOR #####
#sector_colors <- setNames(rep(c("#227CD9","#17C3B2","#FFCB77", "#FE6D73"),
                              #length(levels(Dat$Sector))), levels(Dat$Sector))

# sector_colors <- setNames(rep(c("darkcyan","paleturquoise3","darkseagreen", "seashell"), 
#                               length(levels(Dat$Sector))), levels(Dat$Sector))

# Create the ChemicalClass track
#circos.track(ylim = c(0, 0.05), track.height = 0.05, panel.fun = function(x, y) {
  #sector.index <- CELL_META$sector.index
  #if (sector.index %in% names(sector_colors)) {
    #circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 
                #0.05, col = sector_colors[sector.index], 
                #border = NA)
    # circos.text(mean(CELL_META$xlim), 0.1, sector.index, 
    #             facing = "bending.outside", cex = 1, adj = c(0.5, 1),
    #             niceFacing = TRUE)
  #}
#})


##### TRACK 2 :: METABOLITES #####
# Load color palettes
phthalate_colors<- c("darkmagenta",  "#48C8E4", "#CAF0F8",  "#01497C", "#61A5C2", "#2C7DA0", "#ADD6E5", "#00B4D8","#014F86","#0077B6"   )

pah_colors <- c("#38A385", "#57CC99", "#80ED99", "#C7F9CC")
OPE_colors <- c("#FFE599", "#FFB800")

AllEDC_colors <- ggsci::pal_d3("category20b")(20) # AllEDC colors
AllEDC_colors <- AllEDC_colors[19]


# Create a lookup table for Metabolite colors based on Sector
metabolite_colors <- setNames(rep("gray", length(unique(Dat$Analysis))), unique(Dat$Analysis))

# Assign colors based on the Sector category
for (sector in unique(Dat$Sector)) {
  sector_metabolites <- unique(Dat$Analysis[Dat$Sector == sector])
  
  if (sector == "Phthalate") {
    metabolite_colors[sector_metabolites] <- phthalate_colors[seq_along(sector_metabolites) %% length(phthalate_colors) + 1]
  } else if (sector == "PAH") {
    metabolite_colors[sector_metabolites] <- pah_colors[seq_along(sector_metabolites) %% length(pah_colors) + 1]
  } else if (sector == "OPE") {
    metabolite_colors[sector_metabolites] <- OPE_colors[seq_along(sector_metabolites) %% length(OPE_colors) + 1]
  } else if (sector == "AllEDC") {
    metabolite_colors[sector_metabolites] <- AllEDC_colors
  }
}


# Create the Metabolite track with labels only on the first row of each metabolite
circos.track(ylim = c(0, 0.05), 
             track.height = 0.05, ## originally 0.05
             panel.fun = function(x, y) {
               sector.index <- CELL_META$sector.index
               metabolites <- Dat[Dat$Sector == sector.index, ]  # Filter metabolites for current sector
               
               if (nrow(metabolites) > 0) {
                 seen_metabolites <- c()  # Keep track of labeled metabolites
                 
                 for (i in seq_len(nrow(metabolites))) {
                   metabolite_name <- metabolites$Analysis[i]
                   
                   # Draw the colored rectangles
                   circos.rect(metabolites$x_position[i] - 0.5, 0, metabolites$x_position[i] + 0.5, 0.05, 
                               col = metabolite_colors[metabolite_name], 
                               border = NA)
                   
                   #   # Only label the first occurrence of each metabolite
                   #     if (!(metabolite_name %in% seen_metabolites)) {
                   #   circos.text(x = metabolites$x_position[i], y = 0,
                   #   labels = metabolite_name,
                   #   niceFacing = TRUE,
                   #   facing = "clockwise", cex = 0.5, adj = c(0, 1))
                   #   seen_metabolites <- c(seen_metabolites, metabolite_name)  # Mark as labeled
                   #   }
                   
                 }
               }
             })

###FETAL SEX TRACK####
# Define colors for Sex
sex_colors <- c(All = "black", Male = "blue", Female = "pink")
# Reduce padding so small track height works
circos.par(cell.padding = c(0.001, 0, 0.001, 0))  

# Now add the fetal sex track
circos.track(sectors = levels(Dat$Sector),
             ylim = c(0, 1),  # simple y limits
             track.height = 0.03,  # small height, adjust if needed
             panel.fun = function(x, y) {
               sector.index <- CELL_META$sector.index
               sector_data <- Dat[Dat$Sector == sector.index, ]
               
               for (i in seq_len(nrow(sector_data))) {
                 sex_value <- sector_data$Sample[i]   # note: you used Sample, but Sex is the variable name
                 circos.rect(sector_data$x_position[i] - 0.5, 0,
                             sector_data$x_position[i] + 0.5, 1,
                             col = sex_colors[sex_value],
                             border = NA)
               }
             })

# Function to map logFC values to colors - SYMMETRIZED
map_colors <- function(values) {
  # Define the maximum absolute value for symmetric scaling
  max_abs <- max(abs(values), na.rm = TRUE)
  
  # Generate color palettes
  pal_pos <- colorRampPalette(c("#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F"))(100)
  pal_neg <- colorRampPalette(c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0"))(100)
  
  # Initialize white color vector
  colors <- rep("white", length(values))
  
  # Scale values symmetrically
  colors[values > 0] <- pal_pos[findInterval(values[values > 0], seq(0, max_abs, length.out = 101), all.inside = TRUE)]
  colors[values < 0] <- pal_neg[findInterval(-values[values < 0], seq(0, max_abs, length.out = 101), all.inside = TRUE)]
  return(colors)
}

# Apply the color mapping function
Dat$Color <- map_colors(Dat$EffectEstimate)

# Identify genes that appear in at least two different sectors
gene_sector_counts <- aggregate(Sector ~ miRNA, data = Dat, FUN = function(x) length(unique(x)))
shared_across_sectors <- gene_sector_counts$miRNA[gene_sector_counts$Sector > 1]  # Only keep genes in multiple sectors

sector_y_limits <- rbind(
  ## Phthalate
  c(min(Dat[Dat$Sector == "Phthalate", ]$EffectEstimate) * 1.05, max(Dat[Dat$Sector == "Phthalate", ]$EffectEstimate)*1.05),
  ## PAH
  c(min(Dat[Dat$Sector == "PAH", ]$EffectEstimate) * 1.05, max(Dat[Dat$Sector == "PAH", ]$EffectEstimate)*1.05),
  ## OPE
  c(min(Dat[Dat$Sector == "OPE", ]$EffectEstimate) * 1.05, max(Dat[Dat$Sector == "OPE", ]$EffectEstimate)*1.05),
  ## All EDC
  c(min(Dat[Dat$Sector == "AllEDC", ]$EffectEstimate) * 1.5, max(Dat[Dat$Sector == "AllEDC", ]$EffectEstimate)/50)
)



# Create the heatmap track with only cross-sector shared gene labels

circos.track(sectors = levels(Dat$Sector),
             ylim = c(0, 1),  # Uniform tile height
             track.height = 0.05,  # Adjust height as needed
             panel.fun = function(x, y) {
               sector.index <- CELL_META$sector.index
               sector_data <- Dat[Dat$Sector == sector.index, ]
               
               for (i in seq_len(nrow(sector_data))) {
                 circos.rect(sector_data$x_position[i] - 0.5, 0,
                             sector_data$x_position[i] + 0.5, 1,
                             col = sector_data$Color[i], border = NA)
               }
             })

circos.track(sectors = levels(Dat$Sector),
             ylim = c(0, 1),   # arbitrary y-limits for text positioning
             track.height = 0.2, 
             panel.fun = function(x, y) {
               sector.index <- CELL_META$sector.index
               sector_data <- Dat[Dat$Sector == sector.index, ]
               
               for (i in seq_len(nrow(sector_data))) {
                 gene_name <- sector_data$miRNA[i]
                 # Place gene names at y=0.5 (middle of track)
                 circos.text(sector_data$x_position[i], 0.9, gene_name,
                             facing = "clockwise",
                             niceFacing = TRUE,
                             cex = 0.55,
                             adj = c(1, 0.5))
               }
             })


####### Interior #######
# Get unique genes in the dataset
unique_genes <- unique(Dat$miRNA)

# Create a data frame to store link connections
link_data <- data.frame(from_sector = character(), from_x = numeric(),
                        to_sector = character(), to_x = numeric(), gene = character(),
                        stringsAsFactors = FALSE)

# Loop through each unique gene and find its occurrences
for (gene in unique_genes) {
  gene_rows <- Dat[Dat$miRNA == gene, ] 
  if (nrow(gene_rows) > 1) {
    for (i in 1:(nrow(gene_rows) - 1)) {
      for (j in (i + 1):nrow(gene_rows)) {
        link_data <- rbind(link_data, data.frame(
          from_sector = gene_rows$Sector[i], from_x = gene_rows$x_position[i],
          to_sector = gene_rows$Sector[j], to_x = gene_rows$x_position[j],
          gene = gene
        ))
      }
    }
  } 
}

# Draw the links using circlize
for (i in 1:nrow(link_data)) {
  from_sector <- link_data$from_sector[i]
  to_sector <- link_data$to_sector[i]
  from_x <- link_data$from_x[i]
  to_x <- link_data$to_x[i]
  gene_name <- link_data$gene[i]
  
  metab_row <- Dat[Dat$genes == gene_name & Dat$Sector == "Phthalate", ]
  metab <- if (nrow(metab_row) > 0) metab_row$Metabolite[1] else NA
  link_col <- NA
  link_lwd <- 1
  
  if (from_sector == "Phthalate" && to_sector == "Phthalate") {
    link_col <- "lightgrey"
    link_lwd <- 1
  } else if (from_sector == "Phthalate" && to_sector %in% c("BWadj", "BW:PW", "PW")) {
    if (!is.na(metab) && metab %in% names(metabolite_colors)) {
      if (metab %in% names(metabolite_colors)) {
        link_col <- metabolite_colors[metab]
      } else {
        cat("  --> Metabolite color missing for:", metab, "\n")
        link_col <- "orange"
      }
      link_lwd <- 2
    }
  } else {
    next
  }
  
  if (!is.na(link_col)) {
    circos.link(from_sector, from_x, to_sector, to_x, col = link_col, border = NA, lwd = link_lwd)
  }
}

link_data_filtered <- link_data[link_data$gene %in% shared_across_sectors, ]

unique_shared_genes <- unique(link_data_filtered$gene)

for (i in seq_len(nrow(link_data_filtered))) {
  row <- link_data_filtered[i, ]
  
  circos.link(
    sector.index1 = row$from_sector, point1 = row$from_x,
    sector.index2 = row$to_sector, point2 = row$to_x,
    col = "gray",
    border = NA
  )
}



library(ComplexHeatmap)
library(grid)

# Ensure symmetric range around zero
max_abs <- ceiling(max(abs(Dat$EffectEstimate), na.rm = TRUE) * 100) / 100
break_points <- seq(-max_abs, max_abs, length.out = 11)

# Use bin midpoints for legend labels (Option 1)
mid_points <- (head(break_points, -1) + tail(break_points, -1)) / 2
legend_labels <- sprintf("%.2f", mid_points)

# Define color palette
neg_colors <- colorRampPalette(c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0"))(5)
pos_colors <- colorRampPalette(c("#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F"))(5)
legend_colors <- c(neg_colors, pos_colors)  # total of 10 colors

# Create and draw the legend
heatmap_legend <- Legend(
  labels = legend_labels,
  legend_gp = gpar(fill = legend_colors),
  title = "Effect Estimate",
  title_position = "topcenter",
  ncol = 1
)

grid.newpage()
draw(heatmap_legend, x = unit(0.5, "npc"), y = unit(0.5, "npc"), just = "center")