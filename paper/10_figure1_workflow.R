# ============================================================
# Script: 10_figure1_workflow.R
#
# Purpose:
# This script draws Figure 1, the DONA workflow. It uses no
# data, only the boxes and arrows, so it can be run at any time.
#
# Output:
# Figure saved to:
# the folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")

# one row per box
boxes <- data.frame(
  id = c("input", "cellchat", "cellphonedb", "liana", "scsr", "rank", "keys", "overlaps", "changes", "expression", "consensus", "output"),
  xmin = c(2.2, 0.3, 2.6, 5.3, 7.6, 2.2, 1.2, 0.4, 5.3, 0.4, 5.3, 2.2),
  xmax = c(7.8, 2.4, 4.7, 7.4, 9.7, 7.8, 8.8, 4.5, 9.6, 4.5, 9.6, 7.8),
  ymin = c(12.6, 10.6, 10.6, 10.6, 10.6, 8.6, 6.6, 4.4, 4.4, 2.2, 2.2, 0.2),
  ymax = c(13.6, 11.8, 11.8, 11.8, 11.8, 9.6, 7.6, 5.6, 5.6, 3.4, 3.4, 1.2),
  fill = c("#E8E8E8", tool_colours[["CellChat"]], tool_colours[["CellPhoneDB"]], tool_colours[["LIANA"]], tool_colours[["SingleCellSignalR"]],
           "#E8E8E8", "#F3DDD9", "#E8E8E8", "#E8E8E8", "#E8E8E8", "#F3DDD9", "#D9E2EC"),
  colour = c("grey40", rep("white", 4), "grey40", "#C44E52", "grey40", "grey40", "grey40", "#C44E52", "grey40"),
  label = c(
    "Annotated Seurat object\ntwo conditions, cell groups labelled",
    "CellChat", "CellPhoneDB", "LIANA", "SingleCellSignalR",
    "Rank each tool's interactions within each condition\nand convert scores to percentiles",
    "Translate every ligand and receptor into its genes\nCD8 receptor, CD8_receptor and CD8A_CD8B all become CD8A_CD8B",
    "Interactions reported by\ntwo or more tools",
    "Per tool, label each interaction\nAppears, Disappears or Present in both",
    "Check the ligand is expressed in the sender\nand the receptor in the receiver",
    "Changes three or more\ntools agree on",
    "Ranked tables, consensus tables and plots"),
  stringsAsFactors = FALSE
)
boxes$x <- (boxes$xmin + boxes$xmax) / 2
boxes$y <- (boxes$ymin + boxes$ymax) / 2
boxes$size <- ifelse(boxes$id %in% c("cellchat", "cellphonedb", "liana", "scsr"), 3.4, 3)

# one row per arrow, from the bottom of one box to the top of another
arrows <- data.frame(
  from = c("input", "input", "input", "input", "cellchat", "cellphonedb", "liana", "scsr", "rank", "keys", "keys", "overlaps", "changes"),
  to   = c("cellchat", "cellphonedb", "liana", "scsr", "rank", "rank", "rank", "rank", "keys", "overlaps", "changes", "expression", "consensus"),
  stringsAsFactors = FALSE
)
arrows$x <- boxes$x[match(arrows$from, boxes$id)]
arrows$y <- boxes$ymin[match(arrows$from, boxes$id)]
arrows$xend <- boxes$x[match(arrows$to, boxes$id)]
arrows$yend <- boxes$ymax[match(arrows$to, boxes$id)]

# arrows into the output box
to_output <- data.frame(x = c(boxes$x[boxes$id == "expression"], boxes$x[boxes$id == "consensus"]),
                        y = c(boxes$ymin[boxes$id == "expression"], boxes$ymin[boxes$id == "consensus"]),
                        xend = boxes$x[boxes$id == "output"], yend = boxes$ymax[boxes$id == "output"])

arrow_style <- arrow(length = unit(0.14, "cm"), type = "closed")

workflow_plot <- ggplot() +
  geom_segment(data = rbind(arrows[, c("x", "y", "xend", "yend")], to_output), aes(x = x, y = y, xend = xend, yend = yend), arrow = arrow_style, colour = "grey55", linewidth = 0.3) +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill), colour = "grey70", linewidth = 0.3) +
  geom_text(data = boxes, aes(x = x, y = y, label = label, colour = colour, size = size), lineheight = 1.05) +
  scale_fill_identity() + scale_colour_identity() + scale_size_identity() +
  coord_cartesian(xlim = c(0, 10), ylim = c(0, 13.8), expand = FALSE) +
  theme_void()

save_plot(workflow_plot, "10_figure1_workflow", width = 9, height = 7)
cat("Figure 1 saved to", paper_output, "\n")
