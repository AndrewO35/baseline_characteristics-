library(RPostgreSQL)
connect_aact <- function() dbConnect(dbDriver("PostgreSQL"), dbname="aact",
  host="aact-db.ctti-clinicaltrials.org", port=5432,
  user=Sys.getenv("AACT_USER"), password=Sys.getenv("AACT_PASSWORD"))

# Run from the project root. Retain the original final serious-event filter.
require_serious <- TRUE
extract <- function() {
  drugs <- read.csv("data/drug.csv", stringsAsFactors=FALSE)
  names(drugs)[names(drugs)=="name"] <- "reference_name"
  drugs$drug_name <- trimws(drugs$drug_name)
  stopifnot(nrow(drugs)>0, all(!is.na(drugs$drug_name) & nzchar(drugs$drug_name)))
  drugs$ATC_class <- substr(drugs$ATC_id,1,5)
  con <- connect_aact()
  on.exit(dbDisconnect(con))
  query <- function(...) {
    x <- dbGetQuery(con,paste0(...))
    if (!is.data.frame(x)) stop("AACT query failed")
    x
  }
  dbExecute(con,"SET search_path TO ctgov, public")
  # Aggregate each source separately to avoid multiplying arms and measures.
  agg <- function(tab,col) paste0("(SELECT string_agg(DISTINCT x.",col,
    ", ' | ') FROM ",tab," x WHERE x.nct_id=s.nct_id)")
  candidates <- query("SELECT s.nct_id,s.official_title,s.brief_title,s.phase,
    s.start_date,s.completion_date,s.overall_status,s.enrollment,",
    agg("conditions","name")," AS conditions,",
    agg("browse_conditions","downcase_mesh_term")," AS condition_terms,",
    agg("interventions","name")," AS interventions,",
    agg("browse_interventions","downcase_mesh_term")," AS intervention_terms
    FROM studies s WHERE (s.phase ILIKE '%PHASE3%' OR s.phase ILIKE '%PHASE4%')
    AND s.enrollment >= 300 AND s.start_date >= DATE '1990-01-01'
    AND EXISTS (SELECT FROM designs d WHERE d.nct_id=s.nct_id
      AND d.intervention_model ILIKE '%PARALLEL%')",
    if(require_serious) " AND EXISTS (SELECT FROM reported_event_totals r
      WHERE r.nct_id=s.nct_id AND r.event_type='serious')" else "")
  cancer <- with(candidates,grepl("neoplasia|neoplasm|tumor|tumour|cancer|malignancy|malignancies|malignant|carcinoma",
    paste(conditions,condition_terms,official_title),ignore.case=TRUE))
  trials <- candidates[cancer,]
  # Retain exact sources of original case-insensitive substring matches.
  match_drugs <- function(x, fields) {
    do.call(rbind,lapply(fields,function(f) {
      v <- tolower(x[[f]])
      do.call(rbind,lapply(seq_len(nrow(drugs)),function(j) {
        i <- which(grepl(tolower(drugs$drug_name[j]),v,fixed=TRUE))
        if(length(i)) data.frame(row=i,nct_id=x$nct_id[i],source=f,
          drugs[rep(j,length(i)),],row.names=NULL)
      }))
    }))
  }
  # Identify trials matching the drug list without excluding any trials
  hits <- match_drugs(trials, c(
    "interventions", "intervention_terms", "official_title"
  ))
  
  # Binary indicator
  trials$drug_match <- as.integer(
    trials$nct_id %in% hits$nct_id
  )
  
  # Check distribution
  print(table(trials$drug_match, useNA = "always"))
  stopifnot(nrow(trials)>0,!anyDuplicated(trials$nct_id),all(grepl("^NCT[0-9]{8}$",trials$nct_id)))
  message(nrow(trials)," eligible trials")
  ids <- paste(sprintf("'%s'",trials$nct_id),collapse=",")
  info <- query("SELECT s.nct_id,e.minimum_age,e.maximum_age,e.gender AS eligible_sex,
    e.criteria,e.population,b.description AS brief_summary,
    d.description AS detailed_description,",agg("keywords","name")," AS keywords,
    ",agg("design_outcomes","measure")," AS outcome_names,
    ",agg("design_outcomes","description")," AS outcome_descriptions
    FROM studies s LEFT JOIN eligibilities e USING(nct_id)
    LEFT JOIN brief_summaries b USING(nct_id)
    LEFT JOIN detailed_descriptions d USING(nct_id) WHERE s.nct_id IN (",ids,")")
  trials <- merge(trials,info,all.x=TRUE)
  arms <- query("SELECT i.nct_id,i.id AS intervention_id,i.intervention_type,
    i.name,i.description,g.id AS design_group_id,g.title AS arm,
    g.group_type,g.description AS arm_description FROM interventions i
    LEFT JOIN design_group_interventions l ON l.intervention_id=i.id
    LEFT JOIN design_groups g ON g.id=l.design_group_id WHERE i.nct_id IN (",ids,")")
  links <- match_drugs(arms,"name")
  arms$row <- seq_len(nrow(arms))
  arms <- merge(arms,links,by=c("row","nct_id"),all.x=TRUE)
  arms$row <- NULL
  # Candidate drug matches can include placebo comparators. Review before coding exposure.
  arms$placebo_name <- grepl("placebo",arms$name,ignore.case=TRUE)
  baseline <- query("SELECT m.*,g.title AS arm,g.description AS arm_description
    FROM baseline_measurements m LEFT JOIN result_groups g ON g.id=m.result_group_id
    WHERE m.nct_id IN (",ids,")")
  counts <- query("SELECT * FROM baseline_counts WHERE nct_id IN (",ids,")")
  # Keep all reported measures including totals. Flags aid review and are not diagnoses.
  # Variables of interest
  patterns <- c(
    age = "\\bage(s|d)?\\b|years old",
    sex = "\\b(sex|gender|male|female|men|women)\\b",
    ECOG = "\\becog\\b|eastern cooperative oncology",
    stage = paste0(
      "\\bstag(e[s]?|ing)\\b|\\btnm\\b|\\bfigo\\b|",
      "metasta|advanced|unresectable|resectable|",
      "recurrent|relaps|refractory|localized|",
      "locally extensive|limited.stage|extensive.stage|",
      "\\b[cpy]?t[0-4][a-d]?n[0-3]|\\bm[01][abc]?\\b"
    )
  )
  
  # Identify relevant baseline measurements
  label <- with(
    baseline,
    paste(title, classification, category, units)
  )
  
  for (k in names(patterns)) {
    baseline[[paste0("flag_", k)]] <- grepl(
      patterns[k], label,
      ignore.case = TRUE, perl = TRUE
    )
  }
  
  # Extract relevant text with its original source
  snippets <- function(x, fields, topics) {
    do.call(rbind, lapply(fields, function(f) {
      
      parts <- strsplit(
        ifelse(is.na(x[[f]]), "", x[[f]]),
        "[\\r\\n]+|(?<=[.!?])\\s+",
        perl = TRUE
      )
      
      lines <- trimws(unlist(parts))
      ids <- rep(x$nct_id, lengths(parts))
      
      do.call(rbind, lapply(topics, function(k) {
        
        i <- grep(
          patterns[k], lines,
          ignore.case = TRUE, perl = TRUE
        )
        
        if (length(i)) {
          data.frame(
            nct_id = ids[i],
            topic = k,
            source = f,
            text = lines[i]
          )
        }
      }))
    }))
  }
  
  # ECOG and cancer stage evidence
  evidence <- unique(rbind(
    
    snippets(
      trials,
      c("criteria", "population"),
      c("ECOG", "stage")
    ),
    
    snippets(
      trials,
      c(
        "official_title", "brief_title",
        "conditions", "condition_terms",
        "keywords", "brief_summary",
        "detailed_description",
        "outcome_names", "outcome_descriptions"
      ),
      "stage"
    ),
    
    snippets(
      arms,
      c("name", "description", "arm", "arm_description"),
      "stage"
    ),
    
    snippets(
      baseline,
      c(
        "title", "classification", "category",
        "description", "population_description",
        "arm", "arm_description"
      ),
      "stage"
    )
  ))
  
  # Keep only the required trial-level variables
  # Apply fallback only after cohort selection and drug matching.
  missing_title <- is.na(trials$official_title) | !nzchar(trimws(trials$official_title))
  trials$title_source <- ifelse(missing_title,"brief_title","official_title")
  trials$official_title[missing_title] <- trials$brief_title[missing_title]
  stopifnot(all(!is.na(trials$official_title) & nzchar(trimws(trials$official_title))))
  trials <- trials[, c(
    "nct_id",
    "official_title",
    "title_source",
    "drug_match",
    "criteria",
    "minimum_age",
    "maximum_age",
    "eligible_sex"
  )]
  
  # Add ECOG and stage evidence directly to the dataset
  for (topic in c("ECOG", "stage")) {
    
    e <- evidence[evidence$topic == topic, ]
    
    excerpts <- tapply(
      paste0("[", e$source, "] ", e$text),
      e$nct_id,
      paste,
      collapse = "\n"
    )
    
    trials[[paste0(topic, "_evidence")]] <-
      as.character(excerpts[trials$nct_id])
  }
  
  # Preserve actual baseline measurements by treatment arm
  for (topic in names(patterns)) {
    
    rows <- baseline[
      baseline[[paste0("flag_", topic)]],
    ]
    
    idx <- split(
      seq_len(nrow(rows)),
      factor(rows$nct_id, levels = trials$nct_id)
    )
    
    trials[[paste0("baseline_", topic)]] <-
      unname(lapply(idx, function(i) {
        rows[i, , drop = FALSE]
      }))
  }
  
  # Check that each trial appears only once
  stopifnot(!anyDuplicated(trials$nct_id))
  
  # Save a single dataset
  dir.create("data/Rds",recursive=TRUE,showWarnings=FALSE)
  saveRDS(counts,"data/Rds/baseline_counts.rds")
  saveRDS(
    trials,
    "data/Rds/cancer_trial_characteristics.rds"
  )
  
  return(trials)
}

trials <- extract()