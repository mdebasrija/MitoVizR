# packages ----------------------------------------------------------------

library(shiny) 
library(rentrez)
library(Biostrings)
library(tidyverse)
library(BioCircos)
library(DT)
library(data.table)
library(stringr)

# Fetch data --------------------------------------------------------------

setwd("/home/ubunt/Downloads/MitoVizR/")
# Reference Sequence (FASTA) - NC_012920.1
mtDNAfasta <- entrez_fetch(
  db      = "nucleotide",
  id      = "NC_012920.1",
  rettype = "fasta"
)

mtDNA_vector <- gsub("\n", "", mtDNAfasta) # remove splitting lines
mtDNA_vector <- gsub(">NC_012920.1 Homo sapiens mitochondrion, complete genome",
                     "",
                     mtDNA_vector) #remove header

mito_seq = DNAString(mtDNA_vector) #for subsetting purposes
mito_len <- length(mito_seq) #16569

# Fetch and Process Feature Table 
mtDNA_ft_text <- entrez_fetch(
  db      = "nucleotide",
  id      = "NC_012920.1",
  rettype = "ft"
)

lines = as.data.frame(strsplit(mtDNA_ft_text, "\n"))
names(lines) = "lines"

# --- B. Parsing Logic ---

parse_mito_clean <- function(lines_df) {
  
  raw_features <- list()
  curr_ft <- NULL
  txt <- as.character(lines_df$lines)
  
  for (line in txt) {
    # Coordinate start and end
    if (grepl("^\\d+", line)) { #starts with a number - start of a new feature start\tend\ttype
      parts <- strsplit(trimws(line), "\t")[[1]]
      s <- as.numeric(parts[1])
      e <- as.numeric(parts[2])
      
      # strand definition (+ is heavy)
      strand <- if (s > e) "-" else "+"
      
      # D loop only (it reads 576\t1\tD-loop correctly but fails at 16569\t16024) - so continues on previous feature
      if (length(parts) < 3) {
        if (!is.null(curr_ft)) {
          # append to last detected feature as a continuation
          new_ft <- curr_ft
          new_ft$start  <- min(s, e)
          new_ft$end    <- max(s, e)
          new_ft$strand <- strand 
          raw_features[[length(raw_features) + 1]] <- new_ft
        }
      } else {
        # for D-loop
        type_clean <- trimws(parts[3])
        curr_ft <- list(
          type     = type_clean,   
          start    = min(s, e),
          end      = max(s, e),
          strand   = strand,
          gene     = NA_character_,
          gene_syn = NA_character_,
          product  = NA_character_
        )
        raw_features[[length(raw_features) + 1]] <- curr_ft
      }
      
    } else if (grepl("^\t", line) && !is.null(curr_ft)) {
      
      idx <- length(raw_features)
      clean <- trimws(line) #\t\t\tgene\tTRNT - here it becomes gene\tRNT, same for gene_syn and product
      q_parts <- strsplit(clean, "\t")[[1]] #here it splits into gene and tTRNT 
      
      if (length(q_parts) >= 2) {
        key <- q_parts[1] #first part is gene
        val <- q_parts[2] #second part is tTRNT
        
        if (key == "gene")      raw_features[[idx]]$gene     <- val
        if (key == "gene_syn")  raw_features[[idx]]$gene_syn <- val
        if (key == "product")   raw_features[[idx]]$product  <- val
      }
    }
  }
  
  df_raw <- dplyr::bind_rows(raw_features) %>%
    dplyr::mutate(
      # got stuck on a carriage return last time, using this now
      type     = trimws(gsub("\r", "", type)),
      gene     = trimws(gene),
      gene_syn = trimws(gene_syn),
      product  = trimws(product)
    )
  
  first_non_na <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) NA_character_ else x[1]
  } #first non-NA for gene and gene-syn. 
  
  df_clean <- df_raw %>%
    dplyr::group_by(start, end, strand) %>%
    dplyr::summarise(
      # choose a non-gene type if present, else "gene" (like if an entry has gene and tRNA, it will choose tRNA)
      type = {
        t <- type[type != "gene" & !is.na(type)]
        if (length(t) == 0) "gene" else t[1]
      },
      # gene / gene_syn only from gene rows
      gene     = first_non_na(gene),
      gene_syn = first_non_na(gene_syn),
      # product from non-gene rows
      product  = first_non_na(product),
      .groups  = "drop"
    ) %>%
    # keep only functional feature types
    dplyr::filter(type %in% c("CDS", "tRNA", "rRNA", "D-loop")) %>% #removes misc feature (a regularisation?)
    dplyr::arrange(start)
  
  return(df_clean)
}

genes_db <- parse_mito_clean(lines)


# Manually fix for TRNF/MTTF syn - FASTA did not have this 
genes_db$gene_syn[genes_db$gene=="TRNF" & !is.na(genes_db$gene)] <- "MTTF"

# Gene Alias (MT-...)
genes_db$alias <- NA
has_syn <- !is.na(genes_db$gene_syn)
genes_db$alias[has_syn] <- paste0("MT-", gsub("^MT", "", genes_db$gene_syn[has_syn]))
genes_db$alias[genes_db$type=="D-loop"] = "CONTROL"

# Force D-loop to both strands for visualisation
genes_db$strand[genes_db$type == "D-loop"] <- "Both"


# Variant DB (ClinVar updated Dec 1 2025) --------------------------------------

variant_db = fread(cmd = paste("zcat", "mitochondria_clinvar.vcf.gz", "| grep '^MT'"), sep = "\t", header = FALSE)
names(variant_db) = c("CHR", "Pos", "ID", "Ref", "Alt", "QUAL", "FILTER", "INFO")

max_fields <- max(lengths(strsplit(variant_db$INFO, ";")))   # how many columns at most?
dummy_names <- paste0("V", seq_len(max_fields))             # V1, V2, …

variant_db <- variant_db %>% 
  separate(INFO,
           into  = dummy_names,
           sep   = ";",
           remove = TRUE,      # drop the original INFO column
           fill  = "right")    # shorter rows -> NA

#keeping only the most useful ones for reference
variant_db = subset(variant_db, select = -QUAL)
variant_db = subset(variant_db, select = -FILTER)
variant_db = subset(variant_db, select = -CHR)
variant_db = subset(variant_db, select = -V2)
variant_db$V1 = gsub("ALLELEID=", "", variant_db$V1)
names(variant_db)[names(variant_db)=="V1"] = "ALLELEID"
variant_db$V3 = gsub("CLNDN=", "", variant_db$V3)
names(variant_db)[names(variant_db)=="V3"] = "Disease"
variant_db$V4 = gsub("CLNHGVS=", "", variant_db$V4)
names(variant_db)[names(variant_db)=="V4"] = "HGVS"
variant_db$V5= gsub("CLNREVSTAT=", "", variant_db$V5)
names(variant_db)[names(variant_db)=="V5"] = "CLNREVSTAT"
variant_db$V6= gsub("CLNSIG=", "", variant_db$V6)
names(variant_db)[names(variant_db)=="V6"] = "Pathogenicity"
variant_db$Pathogenicity = str_to_title(variant_db$Pathogenicity)

variant_db = subset(variant_db, select = c("Pos", "Ref", "Alt", "ALLELEID", "Disease", "HGVS", "CLNREVSTAT", "Pathogenicity"))
variant_db$Disease = tolower(variant_db$Disease)

variant_db = variant_db[!variant_db$Pathogenicity %in% c("Affects", "Not_provided", "Conflicting_classifications_of_pathogenicity", "Association_not_found"),]
variant_db = variant_db[variant_db$CLNREVSTAT %in% c("reviewed_by_expert_panel"),] #choice made to keep high conf only


# UI ----------------------------------------------------------------------


ui <- fluidPage(
  titlePanel("MitoContext Inspector"),
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Search here"),
      textInput("query", "Position / Variant / Range:", value = "3243"),
      helpText("Accepted formats: 3243, m.3243, 3200-3300"),
      
      sliderInput("seq_zoom", "Flanking length (+/- bp):", min=5, max=50, value=15),
      
      actionButton("run", "Analyse", class="btn-primary btn-block"),
      hr(),
      uiOutput("status_box")
    ),
    
    mainPanel(
      width = 9,
      tabsetPanel(id="tabs",
                  tabPanel("Dashboard", icon=icon("dashboard"),
                           br(),
                           # Metrics
                           fluidRow(
                             column(4, wellPanel(h5("Region"), h3(textOutput("txt_pos")))),
                             column(4, wellPanel(h5("Ref base"), h3(textOutput("txt_ref"), style="color:darkred"))),
                             column(4, wellPanel(h5("Gene"), h3(textOutput("txt_gene"))))
                           ),
                           # Visuals
                           fluidRow(
                             column(5, h4("Global view"), BioCircosOutput("circos", height="450px", width = "450px")),
                             column(7, h4("Local context (with known pathogenic variants)"), plotOutput("lollipop", height="450px"))
                           ),
                           # Sequence
                           hr(), h5("25 bases sequence context - for single position only"), htmlOutput("seq_out")
                  ),
                  tabPanel("Variant details", icon=icon("table"),
                           br(), DTOutput("dt_vars")
                  )
      )
    )
  )
)


# Server ------------------------------------------------------------------


server <- function(input, output, session) {
  
  # type of input
  q_data <- eventReactive(input$run, {
    raw <- input$query
    s <- 1; e <- 1; type <- "point"
    if(grepl("-", raw)) {
      p <- as.numeric(unlist(strsplit(raw, "-")))
      s <- p[1]; e <- p[2]; type <- "range"
    } else {
      pos <- as.numeric(gsub("\\D", "", raw))
      s <- pos; e <- pos
    }
    list(s=s, e=e, center=floor((s+e)/2), type=type)
  }, ignoreNULL = FALSE)
  
  # known pathogenic variants
  local_data <- reactive({
    q <- q_data()
    w_min <- max(1, q$center - 50)
    w_max <- min(mito_len, q$center + 50)
    v <- variant_db %>% filter(Pos >= w_min & Pos <= w_max)
    list(vars=v)
  })
  
  # circos plot to show genes
  output$circos <- renderBioCircos({
    q <- q_data()
    
    # strand
    genes_h <- genes_db %>% filter(strand == "+" | strand == "Both")
    genes_l <- genes_db %>% filter(strand == "-" | strand == "Both")
    
    # colours
    get_colors <- function(types) {
      case_when(
        types == "tRNA"   ~ "darkorange",
        types == "rRNA"   ~ "bisque",
        types == "CDS"    ~ "lightgreen",
        types == "D-loop" ~ "grey",
        TRUE              ~ "lightgrey" # Fallback
      )
    }
    
    # outer heavy strand
    track_h <- BioCircosArcTrack("Heavy", "chrM", genes_h$start, genes_h$end,
                                 labels = ifelse(!is.na(genes_h$alias), genes_h$alias, genes_h$gene),
                                 colors = get_colors(genes_h$type),
                                 minRadius = 0.90, maxRadius = 0.98)
    
    # inner light strand
    track_l <- BioCircosArcTrack("Light", "chrM", genes_l$start, genes_l$end,
                                 labels = ifelse(!is.na(genes_l$alias), genes_l$alias, genes_l$gene),
                                 colors = get_colors(genes_l$type),
                                 minRadius = 0.80, maxRadius = 0.88)
    
    # highlight on hover
    track_focus <- BioCircosBackgroundTrack("Focus", "chrM", q$s, q$e,
                                            color = "#FF0000", opacity = 0.4,
                                            minRadius = 0.70, maxRadius = 1.0)
    
    # plotting
    BioCircos(track_h + track_l + track_focus, 
              genome = list("chrM" = mito_len),
              genomeLabelDisplay = FALSE, 
              genomeTicksScale = 1000, # ticks every 1000 bp
              genomeTicksDisplay = TRUE,
              displayGenomeBorder = FALSE 
    )
  })
  
  # lollipop for known variants
  output$lollipop <- renderPlot({
    q <- q_data()
    rad <- input$seq_zoom
    s <- max(1, q$center - rad)
    e <- min(mito_len, q$center + rad)
    
    # sequence layer
    raw_seq <- as.character(subseq(mito_seq, s, e))
    seq_df <- data.frame(Pos = s:e, Base = strsplit(raw_seq, "")[[1]], stringsAsFactors=F)
    
    # gene layer
    genes_local <- genes_db %>%
      filter(end >= s & start <= e) %>%
      mutate(PlotStart = pmax(start, s), PlotEnd = pmin(end, e))
    
    # variant layer
    vars_raw <- variant_db %>% filter(Pos >= s & Pos <= e)
    
    # stacking for multiple variants in same position
    vars_points <- vars_raw %>%
      group_by(Pos) %>%
      mutate(
        StackOrder = row_number(),
        Y_Height = 1.5 + (StackOrder - 1) * 0.7 
      ) %>%
      ungroup()
    
    # coordinates for stacks
    vars_labels <- vars_points %>%
      group_by(Pos) %>%
      summarise(
        Max_Y = max(Y_Height),
        # combine labels into one string: "3243:A>G | 3243:A>T"
        Label = paste(paste0(Pos, ":", Ref, ">", Alt), collapse = "  |  ")
      )
    
    # dynamic ylim
    p <- ggplot() + theme_void() + xlim(s - 0.5, e + 0.5) + ylim(-1.5, 6.0)
    
    # gene
    if(nrow(genes_local) > 0) {
      genes_local$Label <- ifelse(!is.na(genes_local$alias), genes_local$alias, genes_local$gene)
      genes_local$Label[is.na(genes_local$Label)] <- genes_local$type[is.na(genes_local$Label)]
      
      p <- p + geom_rect(data = genes_local,
                         aes(xmin=PlotStart-0.45, xmax=PlotEnd+0.45, ymin=-1.2, ymax=-0.4, fill=type),
                         alpha=0.3, show.legend=FALSE) +
        geom_text(data=genes_local, aes(x=(PlotStart+PlotEnd)/2, y=-0.8, label=Label), size=3)
    }
    
    # sequence
    p <- p + geom_text(data=seq_df, aes(x=Pos, y=0, label=Base, color=Base), size=6, fontface="bold") +
      scale_color_manual(values=c("A"="#E41A1C", "T"="#377EB8", "G"="#4DAF4A", "C"="#984EA3"), 
                         guide="none")
    
    # variant
    if(nrow(vars_points) > 0) {
      p <- p + 
        # stick
        geom_segment(data=vars_labels, aes(x=Pos, xend=Pos, y=0.4, yend=Max_Y), color="grey30", size=1) +
        
        # circles
        geom_point(data=vars_points, aes(x=Pos, y=Y_Height, fill=Pathogenicity), 
                   shape=21, color="black", size=5, stroke=1) +
        
        # combined label
        geom_text(data=vars_labels, aes(x=Pos, y=Max_Y + 0.3, label=Label), 
                  size=4, fontface="bold", angle=90, hjust=0) +
        
        scale_fill_manual(values=c("Pathogenic"="red", "Likely_pathogenic"="orange", "Benign"="green", "Drug_response"="palevioletred", "Uncertain_significance" = "grey70", "Likely_benign" = "lightgreen", "Likely_pathogenic|Drug_response"="bisque3", "Pathogenic|Drug_response" = "moccasin"), name="Clinical Significance") +
        
        theme(legend.position = "bottom", legend.direction = "horizontal", legend.title = element_text(face="bold"))
    }
    
    p + annotate("rect", xmin=q$center-0.5, xmax=q$center+0.5, ymin=-0.3, ymax=0.3, color="black", fill=NA, size=1)
  })
  
  
  # text output
  output$txt_pos <- renderText({ q <- q_data(); if(q$type=="range") paste(q$s,"-",q$e) else paste("m.", q$s) })
  output$txt_ref <- renderText({ q <- q_data(); if(q$type=="range") "Range" else as.character(subseq(mito_seq, q$s, q$s)) })
  
  output$txt_gene <- renderText({
    q <- q_data()
    hit <- genes_db %>% filter(start <= q$center & end >= q$center)
    if(nrow(hit) > 0) paste(unique(ifelse(!is.na(hit$alias), hit$alias, hit$gene)), collapse=", ") else "Intergenic"
  })
  
  output$seq_out <- renderUI({
    q <- q_data()
    s <- max(1, q$center - 25); e <- min(mito_len, q$center + 25)
    seq_str <- as.character(subseq(mito_seq, s, e))
    mid <- q$center - s + 1
    
    txt <- paste0(substr(seq_str, 1, mid-1), " [", substr(seq_str, mid, mid), "] ", substr(seq_str, mid+1, nchar(seq_str)))
    
    # context +/- 25 bp display
    HTML(paste0("<pre style='font-size: 24px; font-weight: 900; border: none; background: none;'>", 
                txt, 
                "</pre>"))
  })
  
  output$status_box <- renderUI({
    n <- nrow(local_data()$vars)
    if(n > 0) {
      tagList(div(class="alert alert-danger", paste(n, "known variants.")), actionButton("jump", "Details"))
    } else {
      div(class="alert alert-success", "No known variants.")
    }
  })
  
  output$dt_vars <- renderDT({ datatable(local_data()$vars, options=list(dom='t')) })
  observeEvent(input$jump, { updateTabsetPanel(session, "tabs", selected="Variant details") })
}

shinyApp(ui, server)