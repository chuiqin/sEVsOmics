# ============================================================================
# Multi-omics Data Visualization Shiny App for MSCs-sEVs
# Differential analysis, heatmap, and bar chart for proteomics, metabolomics, and miRNA
# ============================================================================

# ============================================================================
# 0. Load required packages
# ============================================================================
library(shiny)
library(bslib)
library(shinycssloaders)
library(DT)
library(plotly)
library(ggplot2)
library(tidyverse)
library(SummarizedExperiment)
library(DEP2)
library(ComplexHeatmap)
library(circlize)
library(ropls)
library(ashr)

# ============================================================================
# 0.1 Set static resource path for accessing images in data folder
# ============================================================================
addResourcePath("data", "data")

# ============================================================================
# 1. Data loading (with error handling)
# ============================================================================
read_rds_with_sev_names <- function(path) {
  object <- readRDS(path)
  object_colnames <- colnames(object)

  if (!is.null(object_colnames)) {
    colnames(object) <- gsub("exo", "sEV", object_colnames, fixed = TRUE)
  }

  object
}

load_data <- function() {
  data_list <- list()

  # Proteomics data
  if (file.exists("./data/02.imp_pg.protein.modified.rds")) {
    data_list$protein <- read_rds_with_sev_names("./data/02.imp_pg.protein.modified.rds")
    colData(data_list$protein)$condition <- colData(data_list$protein)$Condition
  } else {
    data_list$protein <- NULL
  }

  # Metabolomics data
  if (file.exists("./data/03.imp_pg.metabolism.modified.rds")) {
    data_list$metabolism <- read_rds_with_sev_names("./data/03.imp_pg.metabolism.modified.rds")
    colData(data_list$metabolism)$condition <- colData(data_list$metabolism)$Condition
  } else {
    data_list$metabolism <- NULL
  }

  if (file.exists("./data/03.data.merge.metabolism.modified.rds")) {
    data_list$metabolism_anno <- read_rds_with_sev_names("./data/03.data.merge.metabolism.modified.rds")
  } else {
    data_list$metabolism_anno <- NULL
  }

  # miRNA data
  if (file.exists("./data/04.imp_pg.miRNA.modified.rds")) {
    data_list$mirna <- read_rds_with_sev_names("./data/04.imp_pg.miRNA.modified.rds")
    colData(data_list$mirna)$condition <- colData(data_list$mirna)$Condition
  } else {
    data_list$mirna <- NULL
  }

  if (file.exists("./data/04.miRNA.anno.modified.rds")) {
    data_list$mirna_anno <- read_rds_with_sev_names("./data/04.miRNA.anno.modified.rds")
  } else {
    data_list$mirna_anno <- NULL
  }

  return(data_list)
}

data_all <- load_data()

# ============================================================================
# 2. Helper functions
# ============================================================================

# Get all conditions for an omics dataset
get_conditions <- function(se_obj) {
  if (is.null(se_obj)) return(character(0))
  sort(unique(colData(se_obj)$condition))
}

# Subset data by selected groups and run differential analysis (proteomics/miRNA)
run_protein_diff <- function(se_obj, group1, group2, p_thresh, adj_p_thresh, lfc_thresh) {
  req(se_obj, group1, group2)
  req(length(group1) > 0, length(group2) > 0)

  all_conditions <- c(group1, group2)
  data_condition <- se_obj[, colData(se_obj)$condition %in% all_conditions]

  colData(data_condition)$temp <- ifelse(
    colData(data_condition)$condition %in% group2, "group2", "group1"
  )
  colData(data_condition)$condition <- colData(data_condition)$temp

  # Differential Analysis
  marker <- test_diff(data_condition,
    type = "control",
    control = "group2",
    fdr.type = "BH"
  )

  # Extract full results (rownames = feature names)
  res <- rowData(marker) %>%
    as.data.frame() %>%
    rownames_to_column(var = "Feature")

  # Identify column names (DEP2 prefixes contrast names, e.g., group1_vs_group2_diff)
  all_cols <- colnames(res)
  lfc_col   <- grep("_diff$|^diff$", all_cols, value = TRUE)[1]
  pval_col  <- grep("p\\.val", all_cols, value = TRUE)[1]
  padj_col  <- grep("p\\.adj", all_cols, value = TRUE)[1]
  if (is.na(lfc_col))  lfc_col  <- "log2FC"
  if (is.na(pval_col)) pval_col <- "p_value"
  if (is.na(padj_col)) padj_col <- "p_val_adj"

  # Mark significance based on thresholds
  res <- res %>%
    mutate(
      significant = case_when(
        .data[[padj_col]] <= adj_p_thresh &
          abs(.data[[lfc_col]]) >= lfc_thresh &
          .data[[lfc_col]] > 0 ~ "Up",
        .data[[padj_col]] <= adj_p_thresh &
          abs(.data[[lfc_col]]) >= lfc_thresh &
          .data[[lfc_col]] < 0 ~ "Down",
        TRUE ~ "Not significant"
      )
    ) %>%
    select(-any_of(c("nNonZero", "num_NAs")))

  expr_mat <- assay(data_condition)
  sample_info <- colData(data_condition) %>% as.data.frame()

  list(
    results = res,
    expr_mat = expr_mat,
    sample_info = sample_info,
    data_condition = data_condition
  )
}

# Differential analysis for metabolomics
run_metab_diff <- function(se_obj, group1, group2, p_thresh, adj_p_thresh,
                           lfc_thresh, vip_thresh, anno_data) {
  req(se_obj, group1, group2)
  req(length(group1) > 0, length(group2) > 0)

  all_conditions <- c(group1, group2)
  data_condition <- se_obj[, colData(se_obj)$condition %in% all_conditions]
  req(ncol(data_condition) >= 3)

  colData(data_condition)$temp <- ifelse(
    colData(data_condition)$condition %in% group2, "group2", "group1"
  )
  colData(data_condition)$condition <- colData(data_condition)$temp

  final_norm_data <- assay(data_condition)
  control_idx <- which(data_condition$condition == "group2")
  exp_idx <- which(data_condition$condition == "group1")

  req(length(control_idx) >= 1, length(exp_idx) >= 1)

  # PLS-DA analysis (fallback to VIP=1 on failure)
  vip_values <- tryCatch({
    plsda_result <- opls(t(final_norm_data),
      colData(data_condition)$condition,
      predI = NA, orthoI = 0,
      crossvalI = min(5, ncol(final_norm_data)),
      permI = min(200, ncol(final_norm_data))
    )
    vv <- getVipVn(plsda_result)
    if (is.null(vv) || length(vv) == 0) {
      vv <- rep(1, nrow(final_norm_data))
      names(vv) <- rownames(final_norm_data)
    }
    vv
  }, error = function(e) {
    message("PLS-DA failed, using VIP=1 for all features: ", e$message)
    vv <- rep(1, nrow(final_norm_data))
    names(vv) <- rownames(final_norm_data)
    vv
  })

  # Ensure VIP values align with expression matrix rownames
  common_names <- intersect(names(vip_values), rownames(final_norm_data))
  if (length(common_names) < length(rownames(final_norm_data))) {
    missing <- setdiff(rownames(final_norm_data), names(vip_values))
    fill_vals <- rep(1, length(missing))
    names(fill_vals) <- missing
    vip_values <- c(vip_values[common_names], fill_vals)
  }
  vip_values <- vip_values[rownames(final_norm_data)]

  # t-test (for each metabolite)
  grp <- colData(data_condition)$condition
  p_values <- apply(final_norm_data, 1, function(x) {
    tryCatch({
      x1 <- x[control_idx]
      x2 <- x[exp_idx]
      if (length(unique(x1)) <= 1 && length(unique(x2)) <= 1) return(NA_real_)
      t.test(x ~ grp)$p.value
    }, error = function(e) NA_real_)
  })
  adj_p_values <- p.adjust(p_values, method = "fdr")

  # Build results table
  res <- data.frame(
    Feature = rownames(final_norm_data),
    VIP = vip_values,
    p_value = p_values,
    adj_p_value = adj_p_values,
    Control_mean = apply(final_norm_data[, control_idx, drop = FALSE], 1, mean,
                         na.rm = TRUE),
    Treatment_mean = apply(final_norm_data[, exp_idx, drop = FALSE], 1, mean,
                           na.rm = TRUE),
    log2FC = apply(final_norm_data, 1, function(x) {
      mean(x[exp_idx], na.rm = TRUE) - mean(x[control_idx], na.rm = TRUE)
    }),
    row.names = NULL
  )

  # Mark significance (NA treated as not significant)
  res <- res %>%
    mutate(
      significant = case_when(
        !is.na(VIP) & !is.na(adj_p_value) & !is.na(log2FC) &
          VIP >= vip_thresh & adj_p_value <= adj_p_thresh & log2FC >= lfc_thresh ~ "Up",
        !is.na(VIP) & !is.na(adj_p_value) & !is.na(log2FC) &
          VIP >= vip_thresh & adj_p_value <= adj_p_thresh & log2FC <= -lfc_thresh ~ "Down",
        TRUE ~ "Not significant"
      )
    )

  # Add metabolite annotations
  if (!is.null(anno_data)) {
    anno_cols <- intersect(
      c("Metabolite name", "Ontology", "Inchikey", "SMILES",
        "KEGGID", "CID", "HMDBID", "Superclass", "Class"),
      colnames(anno_data)
    )
    res <- res %>%
      left_join(anno_data[, anno_cols, drop = FALSE],
                by = c("Feature" = "Metabolite name"))
  }

  res <- res %>% arrange(desc(log2FC))

  list(
    results = res,
    expr_mat = final_norm_data,
    sample_info = colData(data_condition) %>% as.data.frame(),
    data_condition = data_condition
  )
}

# miRNA Differential Analysis
run_mirna_diff <- function(se_obj, group1, group2, p_thresh, adj_p_thresh,
                           lfc_thresh, anno_data) {
  req(se_obj, group1, group2)
  req(length(group1) > 0, length(group2) > 0)

  all_conditions <- c(group1, group2)
  data_condition <- se_obj[, colData(se_obj)$condition %in% all_conditions]

  colData(data_condition)$temp <- ifelse(
    colData(data_condition)$condition %in% group2, "group2", "group1"
  )
  colData(data_condition)$condition <- colData(data_condition)$temp
  colData(data_condition)$condition <- as.factor(colData(data_condition)$condition)

  marker <- test_diff_deg(data_condition,
    type = "control",
    control = "group2",
    lfcshark = TRUE
  )

  res <- as.data.frame(marker@test_result) %>%
    rownames_to_column(var = "gene")

  colnames(res)[4:6] <- c("avg_log2FC", "p_val", "p_val_adj")
  res <- res %>% dplyr::filter(!is.na(.data$p_val))

  res <- res %>%
    mutate(
      significant = case_when(
        p_val_adj <= adj_p_thresh & avg_log2FC >= lfc_thresh ~ "Up",
        p_val_adj <= adj_p_thresh & avg_log2FC <= -lfc_thresh ~ "Down",
        TRUE ~ "Not significant"
      )
    )

  # Annotate miRNA
  if (!is.null(anno_data)) {
    res <- res %>%
      left_join(anno_data, by = c("gene" = "miRNA")) %>%
      group_by(gene) %>%
      summarise(
        group1_vs_group2_baseMean = dplyr::first(group1_vs_group2_baseMean),
        group1_vs_group2_diff = dplyr::first(group1_vs_group2_diff),
        avg_log2FC = dplyr::first(avg_log2FC),
        p_val = dplyr::first(p_val),
        p_val_adj = dplyr::first(p_val_adj),
        significant = dplyr::first(significant),
        Target_Gene = paste(na.omit(unique(`Target Gene`)), collapse = ","),
        .groups = "drop"
      )
  }

  res <- res %>% arrange(avg_log2FC)

  expr_mat <- assay(marker@rlg)
  ntf_mat  <- assay(marker@ntf)
  sample_info <- colData(data_condition) %>% as.data.frame()

  list(
    results = res,
    expr_mat = expr_mat,
    ntf_mat = ntf_mat,
    sample_info = sample_info,
    data_condition = data_condition
  )
}

# ============================================================================
# 3. Color definitions
# ============================================================================
color_up   <- "#E64B35"   # Up: red
color_down <- "#4DBBD5"   # Down: blue
color_ns   <- "#999999"   # Not significant: gray

# Fixed color mapping for Group1 / Group2 (consistent across omics views)
group_colors <- c(
  "group1" = "#E64B35",  # Treatment group: red
  "group2" = "#4DBBD5"   # Control group: blue
)

# ============================================================================
# 4. UI definition
# ============================================================================

# Sidebar helper: group selection
group_select_ui <- function(id_prefix, conditions) {
  tagList(
    h5("Group Selection"),
    selectizeInput(
      paste0(id_prefix, "_group1"),
      "Treatment (Group 1)",
      choices = conditions,
      selected = conditions[1],
      multiple = TRUE,
      options = list(placeholder = "Select one or more conditions")
    ),
    selectizeInput(
      paste0(id_prefix, "_group2"),
      "Control (Group 2)",
      choices = conditions,
      selected = if (length(conditions) >= 2) conditions[2] else conditions[1],
      multiple = TRUE,
      options = list(placeholder = "Select one or more conditions")
    )
  )
}

# Sidebar helper: Parameter Settings（Proteomics/miRNA）
param_ui_protein <- function(id_prefix) {
  tagList(
    h5("Parameter Settings"),
    sliderInput(paste0(id_prefix, "_pval"), "p-value threshold",
      min = 0.001, max = 0.1, value = 0.05, step = 0.001
    ),
    sliderInput(paste0(id_prefix, "_adjpval"), "Adjust p-value threshold",
      min = 0.001, max = 0.1, value = 0.05, step = 0.001
    ),
    sliderInput(paste0(id_prefix, "_lfc"), "Fold Change threshold (log2)",
      min = 0.5, max = 5, value = 2, step = 0.1
    )
  )
}

# Sidebar helper: Parameter Settings（Metabolomics）
param_ui_metab <- function(id_prefix) {
  tagList(
    h5("Parameter Settings"),
    sliderInput(paste0(id_prefix, "_pval"), "p-value threshold",
      min = 0.001, max = 0.1, value = 0.05, step = 0.001
    ),
    sliderInput(paste0(id_prefix, "_adjpval"), "Adjust p-value threshold",
      min = 0.001, max = 0.1, value = 0.05, step = 0.001
    ),
    sliderInput(paste0(id_prefix, "_lfc"), "Fold Change threshold (log2)",
      min = 0.1, max = 5, value = 1, step = 0.1
    ),
    sliderInput(paste0(id_prefix, "_vip"), "VIP threshold",
      min = 0.1, max = 3, value = 1, step = 0.1
    )
  )
}

# ============================================================================
# Main UI
# ============================================================================
ui <- page_navbar(
  title = "MSCs-sEVs Multi-Omics",
  theme = bs_theme(
    version = 5,
    bootswatch = "flatly",
    primary = "#3C5488",
    "enable-rounded" = TRUE
  ),
  header = tags$head(
    tags$style(HTML("
      .main-title { font-size: 1.8rem; font-weight: 700; color: #2c3e50; }
      .subtitle { font-size: 1.1rem; color: #7f8c8d; }
      .section-title { font-size: 1.3rem; font-weight: 600; color: #3C5488; margin-top: 20px; }
      .info-text { font-size: 0.95rem; line-height: 1.8; }
      .info-text b { color: #2c3e50; }
    "))
  ),

  # ==========================================================================
  # Tab 1: Home
  # ==========================================================================
  nav_panel(
    title = "Home",
    icon = icon("home"),

    div(
      class = "container-fluid",
      style = "max-width: 1100px; margin: 0 auto; padding: 30px 20px;",

      # Title
      div(
        class = "text-center mb-4",
        h1("A visualization tool for multi-omics data of MSCs-sEVs",
           class = "main-title"),
        p("Multi-omics Data Visualization — Proteomics · Metabolomics · miRNA",
          class = "subtitle")
      ),

      # Study Design Overview
      div(
        class = "text-center mb-5",
        div(
          class = "card shadow-sm",
          div(class = "card-body",
            h5("Study Design Overview", class = "card-title"),
            tags$img(
              src = "data/theme.png",
              style = "max-width: 100%; height: auto; border-radius: 8px;",
              alt = "Study Design Overview"
            )
          )
        )
      ),

      # Data Group Description
      div(
        class = "card shadow-sm",
        div(class = "card-body",
          h5("Data Group Description", class = "section-title"),
          tags$div(class = "info-text",
            tags$p(
              tags$b("Mix / Single:"),
              "Multiple donor co-culture / Single donor culture"
            ),
            tags$p(
              tags$b("AM / FM / HM:"),
              "Adipose tissue / Foreskin tissue / Umbilical cord-derived Mesenchymal stromal cells"
            ),
            tags$p(
              tags$b("2D / 3D:"),
              "2D culture / 3D culture"
            ),
            tags$p(
              tags$b("exo / cm:"),
              "Extracellular small vesicles / Cell supernatant"
            )
          )
        )
      ),

      # Summary Statistics
      div(
        class = "row mt-4",
        div(class = "col-md-4",
          div(class = "card shadow-sm text-center",
            div(class = "card-body",
              h3(style = "color: #E64B35;",
                 if (!is.null(data_all$protein))
                   nrow(data_all$protein) else 0),
              p("Proteomics features")
            )
          )
        ),
        div(class = "col-md-4",
          div(class = "card shadow-sm text-center",
            div(class = "card-body",
              h3(style = "color: #4DBBD5;",
                 if (!is.null(data_all$metabolism))
                   nrow(data_all$metabolism) else 0),
              p("Metabolomics features")
            )
          )
        ),
        div(class = "col-md-4",
          div(class = "card shadow-sm text-center",
            div(class = "card-body",
              h3(style = "color: #00A087;",
                 if (!is.null(data_all$mirna))
                   nrow(data_all$mirna) else 0),
              p("miRNA features")
            )
          )
        )
      )
    )
  ),

  # ==========================================================================
  # Tab 2: Proteomics
  # ==========================================================================
  nav_panel(
    title = "Proteomics",
    icon = icon("dna"),

    layout_sidebar(
      sidebar = sidebar(
        width = 300,
        h4("Proteomics Settings"),

        # Group selection
        group_select_ui("protein",
          if (!is.null(data_all$protein)) get_conditions(data_all$protein) else character(0)),

        hr(),

        # Analysis Type
        radioButtons("protein_analysis_type", "Analysis Type",
          choices = c("Differential Analysis" = "diff", "Heatmap" = "heatmap", "Bar Chart" = "bar"),
          selected = "diff"
        ),

        hr(),

        # Parameter Settings
        param_ui_protein("protein"),

        hr(),

        # Heatmap/Bar ChartCustom selection (conditional display)
        conditionalPanel(
          "input.protein_analysis_type == 'heatmap'",
          numericInput("protein_heatmap_top", "Show Top N molecules (up + down)",
            value = 5, min = 1, max = 50, step = 1
          ),
          checkboxInput("protein_heatmap_cluster_rows", "Cluster rows (hierarchical)", value = TRUE),
          checkboxInput("protein_heatmap_cluster_cols", "Cluster columns (hierarchical)", value = TRUE),
          textAreaInput("protein_heatmap_custom", "Custom molecules (one per line; leave blank for auto)",
            rows = 3, placeholder = "Enter molecule names, one per line\ne.g.: \nCD9\nCD63"
          )
        ),

        conditionalPanel(
          "input.protein_analysis_type == 'bar'",
          selectizeInput("protein_bar_feature", "Select molecule(s)",
            choices = NULL, multiple = TRUE,
            options = list(maxItems = 10, placeholder = "Select one or more molecules")
          ),
          numericInput("protein_bar_top", "Default: Top N upregulated (if no manual selection)",
            value = 1, min = 1, max = 20, step = 1
          )
        ),

        hr(),

        # Download buttons
        conditionalPanel(
          "input.protein_analysis_type == 'diff'",
          downloadButton("protein_download_csv", "Download CSV", class = "btn-sm")
        ),
        conditionalPanel(
          "input.protein_analysis_type != 'diff'",
          downloadButton("protein_download_png", "Download PNG", class = "btn-sm")
        )
      ),

      # Main panel
      conditionalPanel(
        "input.protein_analysis_type == 'diff'",
        card(
          full_screen = TRUE,
          card_header("Differential Analysis Results"),
          withSpinner(DT::DTOutput("protein_diff_table"), type = 6)
        )
      ),
      conditionalPanel(
        "input.protein_analysis_type == 'heatmap'",
        card(
          full_screen = TRUE,
          card_header("Heatmap of Differential Molecules"),
          withSpinner(plotOutput("protein_heatmap", height = "650px"), type = 6)
        )
      ),
      conditionalPanel(
        "input.protein_analysis_type == 'bar'",
        card(
          full_screen = TRUE,
          card_header("Bar Chart of Differential Molecules"),
          withSpinner(plotlyOutput("protein_bar", height = "550px"), type = 6)
        )
      )
    )
  ),

  # ==========================================================================
  # Tab 3: Metabolomics
  # ==========================================================================
  nav_panel(
    title = "Metabolomics",
    icon = icon("flask"),

    layout_sidebar(
      sidebar = sidebar(
        width = 300,
        h4("Metabolomics Settings"),

        group_select_ui("metab",
          if (!is.null(data_all$metabolism)) get_conditions(data_all$metabolism) else character(0)),

        hr(),

        radioButtons("metab_analysis_type", "Analysis Type",
          choices = c("Differential Analysis" = "diff", "Heatmap" = "heatmap", "Bar Chart" = "bar"),
          selected = "diff"
        ),

        hr(),

        param_ui_metab("metab"),

        hr(),

        conditionalPanel(
          "input.metab_analysis_type == 'heatmap'",
          numericInput("metab_heatmap_top", "Show Top N molecules (up + down)",
            value = 5, min = 1, max = 50, step = 1
          ),
          checkboxInput("metab_heatmap_cluster_rows", "Cluster rows (hierarchical)", value = TRUE),
          checkboxInput("metab_heatmap_cluster_cols", "Cluster columns (hierarchical)", value = TRUE),
          textAreaInput("metab_heatmap_custom", "Custom molecules (one per line; leave blank for auto)",
            rows = 3, placeholder = "Enter molecule names, one per line"
          )
        ),

        conditionalPanel(
          "input.metab_analysis_type == 'bar'",
          selectizeInput("metab_bar_feature", "Select molecule(s)",
            choices = NULL, multiple = TRUE,
            options = list(maxItems = 10, placeholder = "Select one or more molecules")
          ),
          numericInput("metab_bar_top", "Default: Top N upregulated (if no manual selection)",
            value = 1, min = 1, max = 20, step = 1
          )
        ),

        hr(),

        conditionalPanel(
          "input.metab_analysis_type == 'diff'",
          downloadButton("metab_download_csv", "Download CSV", class = "btn-sm")
        ),
        conditionalPanel(
          "input.metab_analysis_type != 'diff'",
          downloadButton("metab_download_png", "Download PNG", class = "btn-sm")
        )
      ),

      mainPanel_width <- 12,
      conditionalPanel(
        "input.metab_analysis_type == 'diff'",
        card(
          full_screen = TRUE,
          card_header("Differential Analysis Results"),
          withSpinner(DT::DTOutput("metab_diff_table"), type = 6)
        )
      ),
      conditionalPanel(
        "input.metab_analysis_type == 'heatmap'",
        card(
          full_screen = TRUE,
          card_header("Heatmap of Differential Molecules"),
          withSpinner(plotOutput("metab_heatmap", height = "650px"), type = 6)
        )
      ),
      conditionalPanel(
        "input.metab_analysis_type == 'bar'",
        card(
          full_screen = TRUE,
          card_header("Bar Chart of Differential Molecules"),
          withSpinner(plotlyOutput("metab_bar", height = "550px"), type = 6)
        )
      )
    )
  ),

  # ==========================================================================
  # Tab 4: miRNA
  # ==========================================================================
  nav_panel(
    title = "miRNA",
    icon = icon("microscope"),

    layout_sidebar(
      sidebar = sidebar(
        width = 300,
        h4("miRNA Settings"),

        group_select_ui("mirna",
          if (!is.null(data_all$mirna)) get_conditions(data_all$mirna) else character(0)),

        hr(),

        radioButtons("mirna_analysis_type", "Analysis Type",
          choices = c("Differential Analysis" = "diff", "Heatmap" = "heatmap", "Bar Chart" = "bar"),
          selected = "diff"
        ),

        hr(),

        param_ui_protein("mirna"),

        hr(),

        conditionalPanel(
          "input.mirna_analysis_type == 'heatmap'",
          numericInput("mirna_heatmap_top", "Show Top N molecules (up + down)",
            value = 5, min = 1, max = 50, step = 1
          ),
          checkboxInput("mirna_heatmap_cluster_rows", "Cluster rows (hierarchical)", value = TRUE),
          checkboxInput("mirna_heatmap_cluster_cols", "Cluster columns (hierarchical)", value = TRUE),
          textAreaInput("mirna_heatmap_custom", "Custom molecules (one per line; leave blank for auto)",
            rows = 3, placeholder = "Enter molecule names, one per line"
          )
        ),

        conditionalPanel(
          "input.mirna_analysis_type == 'bar'",
          selectizeInput("mirna_bar_feature", "Select molecule(s)",
            choices = NULL, multiple = TRUE,
            options = list(maxItems = 10, placeholder = "Select one or more molecules")
          ),
          numericInput("mirna_bar_top", "Default: Top N upregulated (if no manual selection)",
            value = 1, min = 1, max = 20, step = 1
          )
        ),

        hr(),

        conditionalPanel(
          "input.mirna_analysis_type == 'diff'",
          downloadButton("mirna_download_csv", "Download CSV", class = "btn-sm")
        ),
        conditionalPanel(
          "input.mirna_analysis_type != 'diff'",
          downloadButton("mirna_download_png", "Download PNG", class = "btn-sm")
        )
      ),

      conditionalPanel(
        "input.mirna_analysis_type == 'diff'",
        card(
          full_screen = TRUE,
          card_header("Differential Analysis Results"),
          withSpinner(DT::DTOutput("mirna_diff_table"), type = 6)
        )
      ),
      conditionalPanel(
        "input.mirna_analysis_type == 'heatmap'",
        card(
          full_screen = TRUE,
          card_header("Heatmap of Differential Molecules"),
          withSpinner(plotOutput("mirna_heatmap", height = "650px"), type = 6)
        )
      ),
      conditionalPanel(
        "input.mirna_analysis_type == 'bar'",
        card(
          full_screen = TRUE,
          card_header("Bar Chart of Differential Molecules"),
          withSpinner(plotlyOutput("mirna_bar", height = "550px"), type = 6)
        )
      )
    )
  )
)

# ============================================================================
# 5. Server logic
# ============================================================================
server <- function(input, output, session) {

  # ==========================================================================
  # 5.1 Proteomics analysis
  # ==========================================================================

  # Prepare condition list
  protein_conditions <- reactive({
    req(data_all$protein)
    get_conditions(data_all$protein)
  })

  # Update selectors
  observe({
    conds <- protein_conditions()
    updateSelectizeInput(session, "protein_group1", choices = conds,
      selected = conds[1])
    updateSelectizeInput(session, "protein_group2", choices = conds,
      selected = if (length(conds) >= 2) conds[2] else conds[1])
  })

  # Differential Analysis (reactive)
  protein_diff <- reactive({
    req(input$protein_group1, input$protein_group2)
    run_protein_diff(
      data_all$protein,
      input$protein_group1,
      input$protein_group2,
      input$protein_pval,
      input$protein_adjpval,
      input$protein_lfc
    )
  }) %>% bindCache(input$protein_group1, input$protein_group2,
                    input$protein_pval, input$protein_adjpval, input$protein_lfc)

  # Update bar chart molecule selector
  observe({
    req(protein_diff())
    res <- protein_diff()$results
    sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("Feature")
    sig_down <- res %>% dplyr::filter(.data$significant == "Down") %>% pull("Feature")
    choices <- c(sig_up, sig_down)
    updateSelectizeInput(session, "protein_bar_feature",
      choices = choices,
      selected = if (length(sig_up) >= 1) sig_up[1] else character(0),
      server = TRUE
    )
  })

  # Differential analysis table
  output$protein_diff_table <- DT::renderDT({
    req(protein_diff())
    res <- protein_diff()$results

    # Dynamically identify DEP2-prefixed column names
    all_cols <- colnames(res)
    lfc_display  <- grep("_diff$|^diff$", all_cols, value = TRUE)[1]
    pval_display <- grep("p\\.val", all_cols, value = TRUE)[1]
    padj_display <- grep("p\\.adj", all_cols, value = TRUE)[1]

    display_cols <- intersect(
      c("Feature", lfc_display, pval_display, padj_display, "significant"),
      all_cols
    )
    tbl <- res[, display_cols, drop = FALSE]

    # Rename DEP2-prefixed columns to short names
    colnames(tbl)[colnames(tbl) == lfc_display]  <- "logFC"
    colnames(tbl)[colnames(tbl) == pval_display] <- "p_value"
    colnames(tbl)[colnames(tbl) == padj_display] <- "adj_p_value"

    DT::datatable(tbl,
      options = list(
        pageLength = 25,
        scrollX = TRUE,
        order = list(which(colnames(tbl) == "adj_p_value"), "asc")
      ),
      filter = "top",
      rownames = FALSE,
      class = "display compact"
    ) %>%
      DT::formatRound(
        columns = intersect(c("logFC", "p_value", "adj_p_value"), colnames(tbl)),
        digits = 4
      ) %>%
      DT::formatStyle("significant",
        backgroundColor = DT::styleEqual(
          c("Up", "Down", "Not significant"),
          c("#FDE0DD", "#DDEAF6", "#FFFFFF")
        )
      )
  })

  # Heatmap
  output$protein_heatmap <- renderPlot({
    req(protein_diff())
    res <- protein_diff()$results
    expr <- protein_diff()$expr_mat
    sample_info <- protein_diff()$sample_info

    # Select molecules to display
    custom <- input$protein_heatmap_custom
    if (!is.null(custom) && nchar(trimws(custom)) > 0) {
      features <- strsplit(custom, "[\n,]+")[[1]]
      features <- trimws(features)
      features <- intersect(features, rownames(expr))
    } else {
      top_n <- input$protein_heatmap_top
      sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("Feature")
      sig_down <- res %>% dplyr::filter(.data$significant == "Down") %>% pull("Feature")
      features <- c(head(sig_up, top_n), tail(sig_down, top_n))
    }

    req(length(features) > 0)

    # Match features against expression matrix
    features <- intersect(features, rownames(expr))
    req(length(features) > 0)

    mat <- expr[features, , drop = FALSE]

    # Z-score normalization
    mat_z <- t(scale(t(mat)))

    # Column annotation (group colors)
    col_anno <- HeatmapAnnotation(
      Group = sample_info$condition,
      col = list(Group = group_colors),
      annotation_legend_param = list(Group = list(title = "Group"))
    )

    # Color mapping
    col_fun <- colorRamp2(c(-2, 0, 2), c("#4DBBD5", "white", "#E64B35"))

    ht <- Heatmap(mat_z,
      name = "Z-score",
      col = col_fun,
      top_annotation = col_anno,
      cluster_rows = input$protein_heatmap_cluster_rows,
      cluster_columns = input$protein_heatmap_cluster_cols,
      show_row_names = TRUE,
      show_column_names = TRUE,
      row_names_gp = gpar(fontsize = 9),
      column_names_gp = gpar(fontsize = 8),
      heatmap_legend_param = list(direction = "horizontal"),
      column_title = "Heatmap of Differential Expression"
    )

    draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "right")
  })

  # Bar Chart
  output$protein_bar <- renderPlotly({
    req(protein_diff())
    res <- protein_diff()$results
    expr <- protein_diff()$expr_mat
    sample_info <- protein_diff()$sample_info

    selected_features <- input$protein_bar_feature
    if (is.null(selected_features) || length(selected_features) == 0) {
      top_n <- input$protein_bar_top
      sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("Feature")
      selected_features <- head(sig_up, top_n)
    }

    selected_features <- intersect(selected_features, rownames(expr))
    req(length(selected_features) > 0)

    plot_data <- do.call(rbind, lapply(selected_features, function(f) {
      data.frame(
        Feature = f,
        Sample = colnames(expr),
        Expression = as.numeric(expr[f, ]),
        Group = sample_info$condition,
        stringsAsFactors = FALSE
      )
    }))

    p <- ggplot(plot_data, aes(
      x = .data$Sample, y = .data$Expression,
      fill = .data$Group, text = paste0(
        "Molecule: ", .data$Feature, "<br>",
        "Sample: ", .data$Sample, "<br>",
        "Expression: ", round(.data$Expression, 3), "<br>",
        "Group: ", .data$Group
      )
    )) +
      geom_bar(stat = "identity", position = position_dodge()) +
      facet_wrap(~Feature, scales = "free_y") +
      scale_fill_manual(values = group_colors) +
      labs(x = "", y = "log2(Expression)", fill = "Group",
           title = "Bar Chart of Differential Expression") +
      theme_bw(base_size = 13) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)
      )

    ggplotly(p, tooltip = "text") %>%
      layout(hoverlabel = list(bgcolor = "white", font = list(size = 12)))
  })

  # Proteomics download
  output$protein_download_csv <- downloadHandler(
    filename = function() paste0("protein_diff_", Sys.Date(), ".csv"),
    content = function(file) {
      res <- protein_diff()$results
      write.csv(res, file, row.names = FALSE, fileEncoding = "UTF-8")
    }
  )

  output$protein_download_png <- downloadHandler(
    filename = function() paste0("protein_plot_", Sys.Date(), ".png"),
    content = function(file) {
      png(file, width = 1200, height = 900, res = 150)
      # Re-draw the currently displayed plot
      res <- protein_diff()$results
      expr <- protein_diff()$expr_mat
      sample_info <- protein_diff()$sample_info

      if (input$protein_analysis_type == "heatmap") {
        custom <- input$protein_heatmap_custom
        if (!is.null(custom) && nchar(trimws(custom)) > 0) {
          features <- intersect(trimws(strsplit(custom, "[\n,]+")[[1]]), rownames(expr))
        } else {
          top_n <- input$protein_heatmap_top
          sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("Feature")
          sig_down <- res %>% dplyr::filter(.data$significant == "Down") %>% pull("Feature")
          features <- c(head(sig_up, top_n), tail(sig_down, top_n))
        }
        features <- intersect(features, rownames(expr))
        if (length(features) > 0) {
          mat <- expr[features, , drop = FALSE]
          mat_z <- t(scale(t(mat)))
          col_fun <- colorRamp2(c(-2, 0, 2), c("#4DBBD5", "white", "#E64B35"))
          ht <- Heatmap(mat_z, col = col_fun, name = "Z-score",
            cluster_rows = input$protein_heatmap_cluster_rows,
            cluster_columns = input$protein_heatmap_cluster_cols)
          draw(ht)
        }
      } else if (input$protein_analysis_type == "bar") {
        selected_features <- input$protein_bar_feature
        if (is.null(selected_features) || length(selected_features) == 0) {
          top_n <- input$protein_bar_top
          sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("Feature")
          selected_features <- head(sig_up, top_n)
        }
        selected_features <- intersect(selected_features, rownames(expr))
        if (length(selected_features) > 0) {
          plot_data <- do.call(rbind, lapply(selected_features, function(f) {
            data.frame(
              Feature = f, Sample = colnames(expr),
              Expression = as.numeric(expr[f, ]),
              Group = sample_info$condition, stringsAsFactors = FALSE
            )
          }))
          p <- ggplot(plot_data, aes(x = .data$Sample, y = .data$Expression, fill = .data$Group)) +
            geom_bar(stat = "identity", position = position_dodge()) +
            facet_wrap(~Feature, scales = "free_y") +
            scale_fill_manual(values = group_colors) +
            labs(x = "", y = "log2(Expression)", fill = "Group",
                 title = "Bar Chart of Differential Expression") +
            theme_bw(base_size = 13) +
            theme(axis.text.x = element_text(angle = 45, hjust = 1),
                  legend.position = "bottom", plot.title = element_text(hjust = 0.5))
          print(p)
        }
      }
      dev.off()
    }
  )

  # ==========================================================================
  # 5.2 Metabolomics analysis
  # ==========================================================================

  metab_conditions <- reactive({
    req(data_all$metabolism)
    get_conditions(data_all$metabolism)
  })

  observe({
    conds <- metab_conditions()
    updateSelectizeInput(session, "metab_group1", choices = conds,
      selected = conds[1])
    updateSelectizeInput(session, "metab_group2", choices = conds,
      selected = if (length(conds) >= 2) conds[2] else conds[1])
  })

  metab_diff <- reactive({
    req(input$metab_group1, input$metab_group2)
    run_metab_diff(
      data_all$metabolism,
      input$metab_group1,
      input$metab_group2,
      input$metab_pval,
      input$metab_adjpval,
      input$metab_lfc,
      input$metab_vip,
      data_all$metabolism_anno
    )
  }) %>% bindCache(input$metab_group1, input$metab_group2,
                    input$metab_pval, input$metab_adjpval,
                    input$metab_lfc, input$metab_vip)

  observe({
    req(metab_diff())
    res <- metab_diff()$results
    sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("Feature")
    sig_down <- res %>% dplyr::filter(.data$significant == "Down") %>% pull("Feature")
    choices <- c(sig_up, sig_down)
    updateSelectizeInput(session, "metab_bar_feature",
      choices = choices,
      selected = if (length(sig_up) >= 1) sig_up[1] else character(0),
      server = TRUE
    )
  })

  output$metab_diff_table <- DT::renderDT({
    req(metab_diff())
    res <- metab_diff()$results
    display_cols <- intersect(
      c("Feature", "VIP", "p_value", "adj_p_value", "log2FC", "significant",
        "Superclass", "Class", "KEGGID", "HMDBID"),
      colnames(res)
    )
    tbl <- res[, display_cols, drop = FALSE]

    DT::datatable(tbl,
      options = list(
        pageLength = 25,
        scrollX = TRUE,
        order = list(which(display_cols == "adj_p_value"), "asc")
      ),
      filter = "top",
      rownames = FALSE,
      class = "display compact"
    ) %>%
      DT::formatRound(columns = intersect(
        c("VIP", "p_value", "adj_p_value", "log2FC"), display_cols), digits = 4) %>%
      DT::formatStyle("significant",
        backgroundColor = DT::styleEqual(
          c("Up", "Down", "Not significant"),
          c("#FDE0DD", "#DDEAF6", "#FFFFFF")
        )
      )
  })

  output$metab_heatmap <- renderPlot({
    req(metab_diff())
    res <- metab_diff()$results
    expr <- metab_diff()$expr_mat
    sample_info <- metab_diff()$sample_info

    custom <- input$metab_heatmap_custom
    if (!is.null(custom) && nchar(trimws(custom)) > 0) {
      features <- intersect(trimws(strsplit(custom, "[\n,]+")[[1]]), rownames(expr))
    } else {
      top_n <- input$metab_heatmap_top
      sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("Feature")
      sig_down <- res %>% dplyr::filter(.data$significant == "Down") %>% pull("Feature")
      features <- c(head(sig_up, top_n), tail(sig_down, top_n))
    }

    req(length(features) > 0)

    features <- intersect(features, rownames(expr))
    validate(
      need(length(features) > 0,
           "No significant differential metabolites found. Adjust parameter thresholds or change group selection.")
    )

    mat <- expr[features, , drop = FALSE]
    mat_z <- t(scale(t(mat)))

    col_anno <- HeatmapAnnotation(
      Group = sample_info$condition,
      col = list(Group = group_colors),
      annotation_legend_param = list(Group = list(title = "Group"))
    )

    col_fun <- colorRamp2(c(-2, 0, 2), c("#4DBBD5", "white", "#E64B35"))

    ht <- Heatmap(mat_z,
      name = "Z-score",
      col = col_fun,
      top_annotation = col_anno,
      cluster_rows = input$metab_heatmap_cluster_rows,
      cluster_columns = input$metab_heatmap_cluster_cols,
      show_row_names = TRUE,
      show_column_names = TRUE,
      row_names_gp = gpar(fontsize = 9),
      column_names_gp = gpar(fontsize = 8),
      heatmap_legend_param = list(direction = "horizontal"),
      column_title = "Heatmap of Differential Metabolites"
    )

    draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "right")
  })

  output$metab_bar <- renderPlotly({
    req(metab_diff())
    res <- metab_diff()$results
    expr <- metab_diff()$expr_mat
    sample_info <- metab_diff()$sample_info

    selected_features <- input$metab_bar_feature
    if (is.null(selected_features) || length(selected_features) == 0) {
      top_n <- input$metab_bar_top
      sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("Feature")
      selected_features <- head(sig_up, top_n)
    }

    selected_features <- intersect(selected_features, rownames(expr))
    validate(
      need(length(selected_features) > 0,
           "No significant differential metabolites found. Adjust parameter thresholds or change group selection.")
    )

    plot_data <- do.call(rbind, lapply(selected_features, function(f) {
      data.frame(
        Feature = f,
        Sample = colnames(expr),
        Expression = as.numeric(expr[f, ]),
        Group = sample_info$condition,
        stringsAsFactors = FALSE
      )
    }))

    p <- ggplot(plot_data, aes(
      x = .data$Sample, y = .data$Expression,
      fill = .data$Group, text = paste0(
        "Metabolite: ", .data$Feature, "<br>",
        "Sample: ", .data$Sample, "<br>",
        "Expression: ", round(.data$Expression, 3), "<br>",
        "Group: ", .data$Group
      )
    )) +
      geom_bar(stat = "identity", position = position_dodge()) +
      facet_wrap(~Feature, scales = "free_y") +
      scale_fill_manual(values = group_colors) +
      labs(x = "", y = "log2(Expression)", fill = "Group",
           title = "Bar Chart of Differential Metabolites") +
      theme_bw(base_size = 13) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)
      )

    ggplotly(p, tooltip = "text") %>%
      layout(hoverlabel = list(bgcolor = "white", font = list(size = 12)))
  })

  output$metab_download_csv <- downloadHandler(
    filename = function() paste0("metabolism_diff_", Sys.Date(), ".csv"),
    content = function(file) {
      res <- metab_diff()$results
      write.csv(res, file, row.names = FALSE, fileEncoding = "UTF-8")
    }
  )

  output$metab_download_png <- downloadHandler(
    filename = function() paste0("metabolism_plot_", Sys.Date(), ".png"),
    content = function(file) {
      png(file, width = 1200, height = 900, res = 150)
      res <- metab_diff()$results
      expr <- metab_diff()$expr_mat
      sample_info <- metab_diff()$sample_info

      if (input$metab_analysis_type == "heatmap") {
        custom <- input$metab_heatmap_custom
        if (!is.null(custom) && nchar(trimws(custom)) > 0) {
          features <- intersect(trimws(strsplit(custom, "[\n,]+")[[1]]), rownames(expr))
        } else {
          top_n <- input$metab_heatmap_top
          sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("Feature")
          sig_down <- res %>% dplyr::filter(.data$significant == "Down") %>% pull("Feature")
          features <- c(head(sig_up, top_n), tail(sig_down, top_n))
        }
        features <- intersect(features, rownames(expr))
        if (length(features) > 0) {
          mat <- expr[features, , drop = FALSE]
          mat_z <- t(scale(t(mat)))
          col_fun <- colorRamp2(c(-2, 0, 2), c("#4DBBD5", "white", "#E64B35"))
          ht <- Heatmap(mat_z, col = col_fun, name = "Z-score",
            cluster_rows = input$metab_heatmap_cluster_rows,
            cluster_columns = input$metab_heatmap_cluster_cols)
          draw(ht)
        }
      } else if (input$metab_analysis_type == "bar") {
        selected_features <- input$metab_bar_feature
        if (is.null(selected_features) || length(selected_features) == 0) {
          top_n <- input$metab_bar_top
          sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("Feature")
          selected_features <- head(sig_up, top_n)
        }
        selected_features <- intersect(selected_features, rownames(expr))
        if (length(selected_features) > 0) {
          plot_data <- do.call(rbind, lapply(selected_features, function(f) {
            data.frame(
              Feature = f, Sample = colnames(expr),
              Expression = as.numeric(expr[f, ]),
              Group = sample_info$condition, stringsAsFactors = FALSE
            )
          }))
          p <- ggplot(plot_data, aes(x = .data$Sample, y = .data$Expression, fill = .data$Group)) +
            geom_bar(stat = "identity", position = position_dodge()) +
            facet_wrap(~Feature, scales = "free_y") +
            scale_fill_manual(values = group_colors) +
            labs(x = "", y = "log2(Expression)", fill = "Group",
                 title = "Bar Chart of Differential Metabolites") +
            theme_bw(base_size = 13) +
            theme(axis.text.x = element_text(angle = 45, hjust = 1),
                  legend.position = "bottom", plot.title = element_text(hjust = 0.5))
          print(p)
        }
      }
      dev.off()
    }
  )

  # ==========================================================================
  # 5.3 miRNA analysis
  # ==========================================================================

  mirna_conditions <- reactive({
    req(data_all$mirna)
    get_conditions(data_all$mirna)
  })

  observe({
    conds <- mirna_conditions()
    updateSelectizeInput(session, "mirna_group1", choices = conds,
      selected = conds[1])
    updateSelectizeInput(session, "mirna_group2", choices = conds,
      selected = if (length(conds) >= 2) conds[2] else conds[1])
  })

  mirna_diff <- reactive({
    req(input$mirna_group1, input$mirna_group2)
    run_mirna_diff(
      data_all$mirna,
      input$mirna_group1,
      input$mirna_group2,
      input$mirna_pval,
      input$mirna_adjpval,
      input$mirna_lfc,
      data_all$mirna_anno
    )
  }) %>% bindCache(input$mirna_group1, input$mirna_group2,
                    input$mirna_pval, input$mirna_adjpval, input$mirna_lfc)

  observe({
    req(mirna_diff())
    res <- mirna_diff()$results
    sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("gene")
    sig_down <- res %>% dplyr::filter(.data$significant == "Down") %>% pull("gene")
    choices <- c(sig_up, sig_down)
    updateSelectizeInput(session, "mirna_bar_feature",
      choices = choices,
      selected = if (length(sig_up) >= 1) sig_up[1] else character(0),
      server = TRUE
    )
  })

  output$mirna_diff_table <- DT::renderDT({
    req(mirna_diff())
    res <- mirna_diff()$results
    display_cols <- intersect(
      c("gene", "avg_log2FC", "p_val", "p_val_adj", "significant", "Target_Gene"),
      colnames(res)
    )
    tbl <- res[, display_cols, drop = FALSE]

    # Rename columns to short names
    colnames(tbl)[colnames(tbl) == "avg_log2FC"] <- "logFC"
    colnames(tbl)[colnames(tbl) == "p_val"]      <- "p_value"
    colnames(tbl)[colnames(tbl) == "p_val_adj"]   <- "adj_p_value"

    DT::datatable(tbl,
      options = list(
        pageLength = 25,
        scrollX = TRUE,
        order = list(which(colnames(tbl) == "adj_p_value"), "asc")
      ),
      filter = "top",
      rownames = FALSE,
      class = "display compact"
    ) %>%
      DT::formatRound(columns = intersect(
        c("logFC", "p_value", "adj_p_value"), colnames(tbl)), digits = 4) %>%
      DT::formatStyle("significant",
        backgroundColor = DT::styleEqual(
          c("Up", "Down", "Not significant"),
          c("#FDE0DD", "#DDEAF6", "#FFFFFF")
        )
      )
  })

  output$mirna_heatmap <- renderPlot({
    req(mirna_diff())
    res <- mirna_diff()$results
    expr <- mirna_diff()$expr_mat
    sample_info <- mirna_diff()$sample_info

    custom <- input$mirna_heatmap_custom
    if (!is.null(custom) && nchar(trimws(custom)) > 0) {
      features <- intersect(trimws(strsplit(custom, "[\n,]+")[[1]]), rownames(expr))
    } else {
      top_n <- input$mirna_heatmap_top
      sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("gene")
      sig_down <- res %>% dplyr::filter(.data$significant == "Down") %>% pull("gene")
      features <- c(head(sig_up, top_n), tail(sig_down, top_n))
    }

    req(length(features) > 0)

    features <- intersect(features, rownames(expr))
    req(length(features) > 0)

    mat <- expr[features, , drop = FALSE]
    mat_z <- t(scale(t(mat)))

    col_anno <- HeatmapAnnotation(
      Group = sample_info$condition,
      col = list(Group = group_colors),
      annotation_legend_param = list(Group = list(title = "Group"))
    )

    col_fun <- colorRamp2(c(-2, 0, 2), c("#4DBBD5", "white", "#E64B35"))

    ht <- Heatmap(mat_z,
      name = "Z-score",
      col = col_fun,
      top_annotation = col_anno,
      cluster_rows = input$mirna_heatmap_cluster_rows,
      cluster_columns = input$mirna_heatmap_cluster_cols,
      show_row_names = TRUE,
      show_column_names = TRUE,
      row_names_gp = gpar(fontsize = 9),
      column_names_gp = gpar(fontsize = 8),
      heatmap_legend_param = list(direction = "horizontal"),
      column_title = "Heatmap of Differential miRNAs"
    )

    draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "right")
  })

  output$mirna_bar <- renderPlotly({
    req(mirna_diff())
    res <- mirna_diff()$results
    expr <- mirna_diff()$ntf_mat
    sample_info <- mirna_diff()$sample_info

    selected_features <- input$mirna_bar_feature
    if (is.null(selected_features) || length(selected_features) == 0) {
      top_n <- input$mirna_bar_top
      sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("gene")
      selected_features <- head(sig_up, top_n)
    }

    selected_features <- intersect(selected_features, rownames(expr))
    req(length(selected_features) > 0)

    plot_data <- do.call(rbind, lapply(selected_features, function(f) {
      data.frame(
        Feature = f,
        Sample = colnames(expr),
        Expression = as.numeric(expr[f, ]),
        Group = sample_info$condition,
        stringsAsFactors = FALSE
      )
    }))

    p <- ggplot(plot_data, aes(
      x = .data$Sample, y = .data$Expression,
      fill = .data$Group, text = paste0(
        "miRNA: ", .data$Feature, "<br>",
        "Sample: ", .data$Sample, "<br>",
        "Expression: ", round(.data$Expression, 3), "<br>",
        "Group: ", .data$Group
      )
    )) +
      geom_bar(stat = "identity", position = position_dodge()) +
      facet_wrap(~Feature, scales = "free_y") +
      scale_fill_manual(values = group_colors) +
      labs(x = "", y = "log2(Expression)", fill = "Group",
           title = "Bar Chart of Differential miRNAs") +
      theme_bw(base_size = 13) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)
      )

    ggplotly(p, tooltip = "text") %>%
      layout(hoverlabel = list(bgcolor = "white", font = list(size = 12)))
  })

  output$mirna_download_csv <- downloadHandler(
    filename = function() paste0("mirna_diff_", Sys.Date(), ".csv"),
    content = function(file) {
      res <- mirna_diff()$results
      write.csv(res, file, row.names = FALSE, fileEncoding = "UTF-8")
    }
  )

  output$mirna_download_png <- downloadHandler(
    filename = function() paste0("mirna_plot_", Sys.Date(), ".png"),
    content = function(file) {
      png(file, width = 1200, height = 900, res = 150)
      res <- mirna_diff()$results
      expr <- mirna_diff()$expr_mat
      ntf  <- mirna_diff()$ntf_mat
      sample_info <- mirna_diff()$sample_info

      if (input$mirna_analysis_type == "heatmap") {
        custom <- input$mirna_heatmap_custom
        if (!is.null(custom) && nchar(trimws(custom)) > 0) {
          features <- intersect(trimws(strsplit(custom, "[\n,]+")[[1]]), rownames(expr))
        } else {
          top_n <- input$mirna_heatmap_top
          sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("gene")
          sig_down <- res %>% dplyr::filter(.data$significant == "Down") %>% pull("gene")
          features <- c(head(sig_up, top_n), tail(sig_down, top_n))
        }
        features <- intersect(features, rownames(expr))
        if (length(features) > 0) {
          mat <- expr[features, , drop = FALSE]
          mat_z <- t(scale(t(mat)))
          col_fun <- colorRamp2(c(-2, 0, 2), c("#4DBBD5", "white", "#E64B35"))
          ht <- Heatmap(mat_z, col = col_fun, name = "Z-score",
            cluster_rows = input$mirna_heatmap_cluster_rows,
            cluster_columns = input$mirna_heatmap_cluster_cols)
          draw(ht)
        }
      } else if (input$mirna_analysis_type == "bar") {
        selected_features <- input$mirna_bar_feature
        if (is.null(selected_features) || length(selected_features) == 0) {
          top_n <- input$mirna_bar_top
          sig_up <- res %>% dplyr::filter(.data$significant == "Up") %>% pull("gene")
          selected_features <- head(sig_up, top_n)
        }
        selected_features <- intersect(selected_features, rownames(ntf))
        if (length(selected_features) > 0) {
          plot_data <- do.call(rbind, lapply(selected_features, function(f) {
            data.frame(
              Feature = f, Sample = colnames(ntf),
              Expression = as.numeric(ntf[f, ]),
              Group = sample_info$condition, stringsAsFactors = FALSE
            )
          }))
          p <- ggplot(plot_data, aes(x = .data$Sample, y = .data$Expression, fill = .data$Group)) +
            geom_bar(stat = "identity", position = position_dodge()) +
            facet_wrap(~Feature, scales = "free_y") +
            scale_fill_manual(values = group_colors) +
            labs(x = "", y = "log2(Expression)", fill = "Group",
                 title = "Bar Chart of Differential miRNAs") +
            theme_bw(base_size = 13) +
            theme(axis.text.x = element_text(angle = 45, hjust = 1),
                  legend.position = "bottom", plot.title = element_text(hjust = 0.5))
          print(p)
        }
      }
      dev.off()
    }
  )
}

# ============================================================================
# 6. Run App
# ============================================================================
shinyApp(ui = ui, server = server)
