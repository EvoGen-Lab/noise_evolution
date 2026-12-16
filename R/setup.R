###############################################################
### setup.R
### Session setup shared by analysis.R, power_analysis.R and
### external_validation.R: package check (renv), project paths and
### output folders, class names and color palettes, and the shared
### function library. Defines no functions. Each script loads it with
###   library(here); source(here("R", "setup.R"))
### and then loads its own packages and any analysis-specific
### function file.
###############################################################

# renv pins every package to the version recorded in renv.lock. Run
# renv::restore() once on a new machine
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
renv::status()

# here() anchors every path to the project root so that functions and data load correctly
library(here)
stopifnot(file.exists(here("R", "functions.R")))
source(here("R", "functions.R"))

# data/ holds everything read from disk. cluster_inputs and cluster_outputs
# carry *_inputs.rda and *_output.rda to and from the SLURM cluster.
SC.DIR       <- here("data", "single_cell")
GENOME.DIR   <- here("data", "genomes")
EXTERNAL.DIR <- here("data", "external")
INPUT.DIR    <- here("data", "cluster_inputs")
OUTPUT.DIR   <- here("data", "cluster_outputs")

# results/ holds everything this script writes. checkpoints hold the
# section{N}_checkpoint.rda files, console holds a copy of what each section
# prints to the R console (section{N}_console.txt), and tables holds .csv files.
CHECKPOINT.DIR <- here("results", "checkpoints")
CONSOLE.DIR    <- here("results", "console")
TABLE.DIR      <- here("results", "tables")

# figures/ holds main text figures, extended data/supplement figures, and everything
# else (diagnostic and exploratory plots)
FIGURE.DIR <- here("figures")
for (d in c(INPUT.DIR, OUTPUT.DIR, CHECKPOINT.DIR, CONSOLE.DIR, TABLE.DIR,
            file.path(FIGURE.DIR, c("main", "extended", "extra")))) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Classes (Methods: Classification; classify_two_test() in R/functions.R), in the order of every figure and table. The group is what the two primary tests
# establish; a resolved split adds a sub-label ("<group>: <sub-label>") and an unresolved split leaves the bare group name. The figures label bars by
# sub-label under a group heading (class_count_barplot()). Each branch with both primaries different has four classes: the equivalent sub-label in the
# middle, the two "larger", "partial" or "nearer" sub-labels on either side of it, and the bare group. Inheritance runs from Sc to Se, then Overdominant
# and Underdominant. A bare group takes a light tint of its group's colour. Trans inheritance uses the classes of inheritance (TDOM.CLASS).
REG.CLASS <- c("No difference: conserved", "No difference", "Cis: only", "Cis", "Trans", "Trans: only",
               "Cis + trans: cis larger", "Cis + trans: equal", "Cis + trans: trans larger", "Cis + trans",
               "Opposing: cis larger", "Opposing: compensatory", "Opposing: trans larger", "Opposing")
DOM.CLASS <- c("No difference: conserved", "No difference", "Sc-like: dominant", "Sc-like", "Between parents: partial Sc", "Between parents: additive",
               "Between parents: partial Se", "Between parents", "Se-like", "Se-like: dominant",
               paste0(rep(c("Overdominant", "Underdominant"), each = 4), c(": nearer Sc", ": parents alike", ": nearer Se", "")))
TDOM.CLASS <- DOM.CLASS
# The groups of the classes (CLASS.TABLE$group). Co-expression pairs, which carry no equivalence tests, are classed into the regulatory groups without the
# equivalence splits, and by the k-interval inheritance scheme (classify_dom()) with its own classes.
REG.GROUP <- c("No difference", "Cis", "Trans", "Cis + trans", "Opposing")
DOM.GROUP <- c("No difference", "Sc-like", "Between parents", "Se-like", "Overdominant", "Underdominant")
COEXPR.REG.CLASS <- c("Conserved", "Cis", "Trans", "Cis + Trans", "Opposing")
COEXPR.DOM.CLASS <- c("Conserved", "Additive", "Sc.Dominant", "Sc.Partial", "Se.Dominant", "Se.Partial", "Overdominant", "Underdominant")

## Color palettes
# Species anchors
SPECIES.COLOR <- c(Sc = "#B5533C", Se = "#3E6B7A")
# Regulatory classes: one hue per group (Cis red, Trans blue, Cis + trans purple, Opposing gold). A bare group is a tint of its group's colour; the
# "cis larger" and "trans larger" classes lean the purple or the gold toward the Cis red and the Trans blue.
COLOR.LIST.1 <- setNames(c("#D4D4CF", "#ECECE7", "#A3201E", "#D59A99", "#9AAFCB", "#1F4E8C", "#832F62", "#6A3D9A", "#484493", "#BBA7D1",
                           "#C46922", "#E0A526", "#897D53", "#F1D69D"), REG.CLASS)
# Inheritance classes: each parent's colour for its dominance and a light tint for the bare Sc-like or Se-like group, a greyer shade of the parent for
# partial dominance, grey for additive and a light grey for the bare Between parents group, plum shades for overdominance and pink shades for
# underdominance, each with a light tint for its bare group. Trans inheritance uses the same colours in the same order.
COLOR.LIST.2 <- setNames(c("#D4D4CF", "#ECECE7", SPECIES.COLOR[["Sc"]], "#DDB1A7", "#A06F61", "#8C8C86", "#657B80", "#B8B8B2", "#A8BCC3", SPECIES.COLOR[["Se"]],
                           "#7A2E4E", "#9C4F70", "#552036", "#C3A0AF", "#D9A7BF", "#E3BDD0", "#BC829D", "#EDD7E2"), DOM.CLASS)
COLOR.LIST.2T <- setNames(unname(COLOR.LIST.2), TDOM.CLASS)
# Co-expression pairs: the group colours of the regulatory classes; partially dominant pairs take the colour of the dominant class toward the same parent.
COLOR.LIST.COEXPR.REG <- setNames(unname(COLOR.LIST.1[c("No difference: conserved", "Cis: only", "Trans: only", "Cis + trans: equal", "Opposing: compensatory")]), COEXPR.REG.CLASS)
COLOR.LIST.COEXPR.DOM <- setNames(c("#D4D4CF", "#8C8C86", SPECIES.COLOR[["Sc"]], SPECIES.COLOR[["Sc"]], SPECIES.COLOR[["Se"]], SPECIES.COLOR[["Se"]], "#7A2E4E", "#D9A7BF"), COEXPR.DOM.CLASS)
# Diverging heatmap ramp (warm = enriched, cool = depleted
COLOR.LIST.3 <- colorRampPalette(c("#70453F","#A2623A","#C8893A","#DDB264","#F7F7F7","#D6ABD6","#BB82C3","#9D57AA","#6F3C79"))(11)
# Warm ramp with monotone lightness
SEQ.ANCHORS <- c("#F6F1E4","#E8C77A","#C98A3A","#8A4A3A","#33384A")
COLOR.SEQ <- colorRampPalette(SEQ.ANCHORS)(100)
# Cell-cycle phases
COLOR.PHASE <- c(G1S = "#A9CBF2", S = "#6F97D9", G2M = "#3F63BF", MG1 = "#132057")
# Power-curve lines follow the same anchors as COLOR.SEQ, minus the cream
# end that vanishes on white
POWER.COLOR <- SEQ.ANCHORS[-1]
# Plum ramp for cluster labels
COLOR.CLUSTER <- c("#D7ACD7", "#A159AF", "#512B59")
# Neutral colors for thresholds and reference lines
COLOR.ACCENT <- "#3A3A3A"
COLOR.GREY <- c(light = "#DADAD5", mid = "#B0B0AB", dark = "#6E6E6A")

# Seed for the steps that carry no seed of their own: each section starts with
# set.seed(SEED.SECTION + n) for section n, so a section gives the same draws whether it runs
# from the top or is resumed from a checkpoint. Steps with their own seed use with_local_seed().
SEED.SECTION <- 100

# The local library follows renv.lock (renv::status() above). The cluster has no renv, so each cluster
# script writes pkg_versions_<script>.csv (copied back with its output); compare those with renv.lock. A
# difference is a warning, not a stop: check_pkg_versions(..., strict = TRUE) stops on a major or minor one.
check_pkg_versions(here("renv.lock"), OUTPUT.DIR)
