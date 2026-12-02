# ============================================================================
# CodPod | prepare_dataset_v4.1_split_only.R
# Lekki workflow do podzialu sekwencji: REF-only, nowy Ensembl, dwa FASTA + pelna legenda.
# Korzysta z NIEZMIENIONYCH funkcji prepare_dataset_v4.1.R.
# Wspolny rdzen podzialu; opcjonalna charakterystyka zalezy od wybranego wariantu.
# Eksport elastyczny: osiem grup REF; laczenie wedlug export_map.
# Nie trenuje modeli CP/ML i nie wykonuje predykcji.
# ============================================================================
# WYMAGANIA: w sesji sa juz definicje funkcji pomocniczych oraz slowniki
# biotypow z V4.1. NIE wykonuj source(calego prepare_dataset_v4.1.R), bo
# uruchomi caly pipeline. Wczytaj same definicje i slowniki (patrz sekcja 00).
# Uruchamiaj dla jednego organizmu i jednego wydania/assembly na raz.
# Wszystkie osoby korzystaja z identycznych plikow REF i normalizacji ID.

# 00. KONFIGURACJA ------------------------------------------------------------
# Przyklad: nowy Ensembl geneset myszy. Zmien sciezki, gatunek, wydanie,
# assembly i prefix dla KAZDEGO organizmu. Wartosci nie sa automatycznie
# odczytywane z plikow: sprawdz metadane pobranego geneset.
# Ustawienia wygenerowane w kalkulatorze CodPod V4.1
ref_fasta <- "cdna.fa.bgz"
ref_gtf <- "genes.gtf.bgz"
organism <- "Mus musculus"
assembly <- "GRCm39"
assembly_accession <- "" # opcjonalny accession, zweryfikuj ze zrodlem
reference_release <- "Ensembl geneset 2026_04"
prefix <- "Mus_GRCm39_2026_04"
ref_id_mode <- "ensembl"
out_dir <- "Mus_GRCm39_2026_04_split_minimal_v4.1"

extract_lnc <- TRUE
ml_neg_mode <- "cds_only"
seed <- 123L
cp_stage_prop <- 0.4
cp_tt_prop <- 0.8
ml_tt_prop <- 0.75
max_n_cp <- 10000
max_n_ml <- 20000
balance_train <- TRUE
exclude_length_mismatch <- TRUE
dedup_mode <- "exact_seq"

# Jawne slowniki biologiczne — zapisane rowniez w run_config.R
pc_biotypes <- c("protein_coding", "IG_C_gene", "IG_D_gene", "IG_J_gene", "IG_V_gene", "TR_C_gene", "TR_D_gene", "TR_J_gene", "TR_V_gene")
lncrna_biotypes <- c("lncRNA", "lincRNA", "antisense", "sense_intronic", "sense_overlapping", "bidirectional_promoter_lncRNA", "3prime_overlapping_ncRNA", "macro_lncRNA", "long_non_coding_RNA")
short_ncrna_biotypes <- c("miRNA", "snRNA", "snoRNA", "rRNA", "sRNA", "scaRNA", "scRNA", "misc_RNA", "ribozyme", "vault_RNA", "Y_RNA", "Mt_rRNA", "Mt_tRNA", "tRNA")
all_ncrna_biotypes <- unique(c(lncrna_biotypes, short_ncrna_biotypes))
stopifnot(!length(intersect(pc_biotypes, all_ncrna_biotypes)), !length(intersect(lncrna_biotypes, short_ncrna_biotypes)))


workflow_variant <- "minimal"
genome_engine <- "none"
genome_fasta <- NULL
calc_kmers <- FALSE
progress_enabled <- TRUE


# Te same nazwy oznaczaja laczenie atomow. Nazwy pos/neg odpowiadaja rolom.
export_map <- c(
  CP_train_neg = "CP_train_PC.fa.gz",
  CP_train_pos = "CP_train_NC.fa.gz",
  CP_test_neg = "CP_test_PC.fa.gz",
  CP_test_pos = "CP_test_NC.fa.gz",
  ML_train_neg = "ML_train_PC.fa.gz",
  ML_train_pos = "ML_train_NC.fa.gz",
  ML_test_neg = "ML_test_PC.fa.gz",
  ML_test_pos = "ML_test_NC.fa.gz"
)

# Pakiety rdzenia podzialu V4.1 (pelna charakterystyka dodatkowo wymaga ggplot2).
suppressPackageStartupMessages({
  library(Biostrings)
  library(rtracklayer)
  library(GenomicRanges)
  library(IRanges)
  library(S4Vectors)
})

# Opcjonalny bootstrap, JESLI funkcje nie zostaly wczesniej wczytane:
# Uruchom ponizsze 5 zakomentowanych linii dla ZAUFANEGO lokalnego V4.1.
# Wybieramy tylko przypisania slownikow i definicje funkcji na najwyzszym
# poziomie; NIE wykonujemy konfiguracji, testow ani kodu glownego.
# dict <- c("pc_biotypes", "lncrna_biotypes", "short_ncrna_biotypes", "all_ncrna_biotypes")
# for (expr in parse(file="prepare_dataset_v4.1.R")) {
#   if (is.call(expr) && identical(expr[[1L]], as.name("<-")) && length(expr)==3L && is.symbol(expr[[2L]]) &&
#       (as.character(expr[[2L]]) %in% dict || (is.call(expr[[3L]]) && identical(expr[[3L]][[1L]], as.name("function"))))) eval(expr)
# }

required_fun <- c("read_reference_fastas", "extract_transcript_ids", "get_tx_meta",
                  "get_exons_by_tx", "flat_exons", "join_by_tx", "calc_fasta_coverage",
                  "check_reference_classes", "load_and_dedup", "inspect_counts",
                  "split_datasets", "extract_subset", "validate_subsets", "write_fasta", "write_tsv")
missing_fun <- required_fun[!vapply(required_fun, exists, logical(1), mode="function", inherits=TRUE)]
if (length(missing_fun)) stop("Wczytaj funkcje V4.1: ", paste(missing_fun, collapse=", "))
stopifnot(exists("pc_biotypes"), exists("lncrna_biotypes"), exists("all_ncrna_biotypes"),
          !length(intersect(pc_biotypes, all_ncrna_biotypes)),
          all(lncrna_biotypes %in% all_ncrna_biotypes),
          all(file.exists(c(ref_fasta, ref_gtf))),
          length(prefix)==1L, grepl("^[A-Za-z0-9_]+$", prefix))
if (dir.exists(out_dir) && length(list.files(out_dir, all.files=TRUE, no..=TRUE)))
  stop("Katalog wynikowy nie jest pusty. Wybierz nowy out_dir.")
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
stopifnot(dir.exists(out_dir), file.access(out_dir, 2)==0L)

# 01. IMPORT I KLUCZE ---------------------------------------------------------
t0 <- proc.time()[["elapsed"]]
ref_input <- read_reference_fastas(ref_fasta, ref_id_mode)
s <- ref_input$seqs
f <- data.frame(transcript_id=extract_transcript_ids(names(s), ref_id_mode),
                fasta_id=extract_transcript_ids(names(s), "exact"),
                original_header=names(s), fasta_files=ref_input$fasta_files,
                seq_length=width(s), has_fasta=TRUE, stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(f$transcript_id), !anyNA(f$transcript_id))
anno_ref <- rtracklayer::import(ref_gtf, format="gtf")
m <- get_tx_meta(anno_ref, ref_id_mode)
# Pelna unia: jeden wiersz na znormalizowany ID z FASTA lub GTF.
# Kolejnosc FASTA zachowujemy, jak w V4.1. To istotne dla powtorzenia losowania.
ids <- union(f$transcript_id, m$transcript_id)
x <- data.frame(transcript_id=ids, source="reference",
                record_id=paste("reference", ids, sep="::"), stringsAsFactors=FALSE)
x <- join_by_tx(join_by_tx(x, f), m)
x$has_fasta <- x$has_fasta %in% TRUE
x$has_gtf <- ids %in% m$transcript_id
x$annotation_status <- ifelse(!x$has_gtf, "annotation_missing",
                              ifelse(!x$has_fasta, "fasta_missing", "matched"))
coverage <- calc_fasta_coverage(f, m, "reference")
write_tsv(coverage, file.path(out_dir, "fasta_gtf_coverage.tsv"))
print(coverage, row.names=FALSE)
check_reference_classes(coverage, extract_lnc)

# 02. MINIMALNE QC: ZGODNOSC WERSJI I DLUGOSCI -------------------------------
# To jedyna kontrola struktury. Nie obliczamy biologicznych cech struktury.
# Sumujemy dlugosci UNIKALNYCH eksonow per transkrypt, tak jak V4.1.
# flat_exons() dodatkowo wykrywa nakladajace/przylegajace eksony.
ex <- get_exons_by_tx(anno_ref, ref_id_mode, engine="gtf")
stopifnot(all(names(ex) %in% m$transcript_id))
z <- flat_exons(ex)
length_sums <- rowsum(matrix(as.double(width(z$z)), ncol=1L), z$owner, reorder=TRUE)
exon_total <- rep(NA_real_, length(ex))
exon_total[as.integer(rownames(length_sums))] <- length_sums[,1L]
x$tx_length <- exon_total[match(x$transcript_id, names(ex))]
x$length_difference <- x$seq_length - x$tx_length
x$length_match <- ifelse(is.na(x$length_difference), NA, x$length_difference==0)
# Dokladnie ta sama definicja wersji co w sekcji 08 V4.1.
fv <- ifelse(grepl("^ENS[A-Z]*T[0-9]+\\.[0-9]+$", x$fasta_id), sub("^.*\\.", "", x$fasta_id), NA_character_)
gv <- x$transcript_version
graw <- x$gtf_transcript_id
suffix <- ifelse(grepl("^ENS[A-Z]*T[0-9]+\\.[0-9]+$", graw), sub("^.*\\.", "", graw), NA_character_)
gv[is.na(gv)] <- suffix[is.na(gv)]
x$version_match <- ifelse(is.na(fv) | is.na(gv), NA, fv==gv)
# NA oznacza brak mozliwosci sprawdzenia, NIE potwierdzona zgodnosc.
# Zachowujemy regule V4.1: wykluczamy jawne FALSE, nie wszystkie NA.
print(table(x$length_match, useNA="ifany"))
print(table(x$version_match, useNA="ifany"))
rm(anno_ref, ex, z, length_sums, exon_total, ref_input)
invisible(gc())

# 03. KLASYFIKACJA BIOLOGICZNA ------------------------------------------------
# Odtworzenie sekcji 09 V4.1 dla input_mode=ensembl i REF-only.
# Klasyfikuje transcript_biotype, NIE gene_biotype, nazwa FASTA ani ORF.
b <- x$transcript_biotype
annotated <- x$has_gtf & !is.na(b) & nzchar(b)
x$main_class <- "annotation_missing"
x$main_class[annotated] <- "ambiguous"
x$main_class[annotated & b %in% pc_biotypes] <- "protein_coding"
x$main_class[annotated & b %in% all_ncrna_biotypes] <- "non_coding"
x$is_lncrna <- rep(NA, nrow(x))
x$is_lncrna[annotated] <- b[annotated] %in% lncrna_biotypes
x$label_source <- ifelse(annotated, "transcript_biotype", NA_character_)
x$label_conflict <- FALSE              # brak zewnetrznych etykiet/hintow FASTA
x$biological_group <- ifelse(x$is_lncrna %in% TRUE, "lncRNA", x$main_class)
x$biological_group[x$main_class=="non_coding" & !(x$is_lncrna %in% TRUE)] <- "nc_other"
print(table(x$biological_group, x$has_fasta, useNA="ifany"))

# 04. PULA MODELOWA I DEDUPLIKACJA --------------------------------------------
# Odtworzenie sekcji 12 V4.1. GTF-only nie ma sekwencji, wiec zostaje
# tylko w pelnej legendzie. FASTA-only i ambiguous nie trafia do treningu.
a <- x[match(f$transcript_id, x$transcript_id), , drop=FALSE]
stopifnot(identical(a$transcript_id, f$transcript_id))
raw_group <- ifelse(a$main_class=="protein_coding", "cds",
             ifelse(a$is_lncrna %in% TRUE, "lnc_ext",
             ifelse(a$main_class=="non_coding", "nc", a$main_class)))
bad_ref <- a$label_conflict | a$version_match %in% FALSE |
           (exclude_length_mismatch & a$length_match %in% FALSE)
raw_group[bad_ref] <- "annotation_missing"
input_records <- data.frame(record_id=a$record_id, source=a$source,
                            old_name=a$original_header, raw_group=raw_group,
                            is_lncrna=a$is_lncrna, seq_char=as.character(s),
                            stringsAsFactors=FALSE)
# Dokladnie identyczne sekwencje: jedna kopia; konflikt PC/NC: wykluczenie.
# lnc_ext ma priorytet nad nc (zachowana polityka V4.1, nie dowod biologiczny).
dane_surowe <- load_and_dedup(df=input_records, extract_lnc=extract_lnc, dedup_mode=dedup_mode)
audit <- attr(dane_surowe, "dedup_audit")
inspect_counts(dane_surowe)

# 05. PODZIAL NA CZTERY KOHORTY ----------------------------------------------
# Funkcja jest ta sama co w V4.1: stratyfikacja po klasie, potem train/test,
# limity na role i balansowanie train. Nie wykonujemy ponownego losowania.
wynik <- split_datasets(df=dane_surowe, prefix=prefix, seed=seed,
                       cp_stage_prop=cp_stage_prop, cp_tt_prop=cp_tt_prop,
                       ml_tt_prop=ml_tt_prop, max_n_cp=max_n_cp, max_n_ml=max_n_ml,
                       balance_train=balance_train, ml_neg_mode=ml_neg_mode,
                       extract_lnc=extract_lnc)
sets <- list(CP_train=extract_subset(wynik, "cp", "train"),
             CP_test=extract_subset(wynik, "cp", "test"),
             ML_train=extract_subset(wynik, "ml", "train"),
             ML_test=extract_subset(wynik, "ml", "test"))
validation <- validate_subsets(sets)
print(validation)
stopifnot(all(validation$shared_ids==0), all(validation$shared_sequences==0),
          all(vapply(sets, function(q) anyDuplicated(as.character(q))==0L, logical(1))))

# 06. PELNA LEGENDA: KAZDY TRANSKRYPT, TAKZE ODRZUCONY -------------------------
# Zachowujemy ID V4.1, record_id do laczenia cech, wersje ID i przyczyne QC.
# ID jest przydzielany przez split tylko rekordom po deduplikacji;
# record_id istnieje dla kazdego ID z unii FASTA/GTF.
L <- wynik$legend
stopifnot(!anyDuplicated(audit$record_id), !anyDuplicated(L$record_id), !anyDuplicated(L$ID),
          all(L$record_id %in% x$record_id), all(audit$record_id %in% x$record_id))
ij <- match(x$record_id, audit$record_id)
ik <- match(x$record_id, L$record_id)
x$organism <- organism; x$assembly <- assembly; x$reference_release <- reference_release
x$assembly_accession <- assembly_accession
x$raw_group <- audit$raw_group[ij]
x$class <- audit$class[ij]             # klasa modelowa; NA dla GTF-only
x$dedup_reason <- audit$reason[ij]
x$representative_record_id <- audit$representative_record_id[ij]
for (nm in c("ID", "stage", "tt_set", "role", "cohort", "drop_reason")) x[[nm]] <- L[[nm]][ik]
x$keep <- L$keep[ik] %in% TRUE
x$assigned_cohort <- NA_character_
assigned <- !is.na(x$stage) & !is.na(x$tt_set)
x$assigned_cohort[assigned] <- paste(toupper(x$stage[assigned]), x$tt_set[assigned], sep="_")
# assigned_cohort to przydzial przed limitami, final_cohort tylko zachowane.
x$final_cohort <- ifelse(x$keep, x$assigned_cohort, NA_character_)
x$final_status <- ifelse(!x$has_fasta, "no_fasta",
                   ifelse(x$keep, "kept", ifelse(!is.na(x$drop_reason), x$drop_reason, x$dedup_reason)))
# Jawne powody QC; dedup_reason pozostaje dokladnie taki, jak zwrocila V4.1.
x$qc_length_failed <- exclude_length_mismatch & x$length_match %in% FALSE
x$qc_version_failed <- x$version_match %in% FALSE
# Neutralne ID w nowych FASTA: V4.1 ID zawiera klase (np. Mus_lnc_...).
# Nie podajemy jej predyktorom w naglowku. Mapowanie tool_id <-> ID i record_id
# pozostaje w tabeli. Numer jest unikalny w danym przebiegu, nie jest stalym
# biologicznym identyfikatorem. Nie lacz dwoch niezaleznych losowan po tool_id.
x$tool_id <- NA_character_
x$tool_id[x$keep] <- paste0(prefix, "_T", sprintf("%09d", seq_len(sum(x$keep))))
stopifnot(!anyDuplicated(x$record_id), !anyDuplicated(x$tool_id[x$keep]),
          !anyNA(x$final_status), sum(x$keep)==sum(lengths(sets)))

# EKSPORT ELASTYCZNY: kohorta + rola --------------------------------------------
# Podzial jest juz ustalony. Eksport nie losuje ani nie zmienia etykiet.
# Nazwy atomow sa stabilne: pos = NC (ML w A1/A2: lnc), neg = PC
# (ML w A2: PC + nc_other). Identyczna nazwa docelowa laczy atomy.
expected_groups <- as.vector(rbind(paste0(c("CP_train","CP_test","ML_train","ML_test"),"_neg"),
                                   paste0(c("CP_train","CP_test","ML_train","ML_test"),"_pos")))
if ("EX_predict" %in% names(sets)) expected_groups <- c(expected_groups,"EX_predict_unknown")
stopifnot(!anyDuplicated(names(export_map)), setequal(names(export_map), expected_groups),
          !anyNA(export_map), all(grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*[.]fa[.]gz$", export_map)),
          !anyDuplicated(tolower(unique(export_map))), all(nchar(export_map)<=200L),
          !any(grepl("^(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])[.]",export_map,ignore.case=TRUE)))
# Zachowujemy kolejnosc grup z mapy; kazda sekwencja ma dokladnie jeden plik.
x$export_group <- NA_character_
x$export_group[x$keep] <- paste(x$final_cohort[x$keep], x$role[x$keep], sep="_")
stopifnot(all(x$export_group[x$keep] %in% names(export_map)))
all_sequences <- do.call(c, unname(sets))
stopifnot(!anyDuplicated(names(all_sequences)), setequal(names(all_sequences),x$ID[x$keep]))
ix_all <- match(names(all_sequences), x$ID)
stopifnot(!anyNA(ix_all))
names(all_sequences) <- x$tool_id[ix_all]
stopifnot(!anyNA(names(all_sequences)), !anyDuplicated(names(all_sequences)))
atom <- x$export_group[ix_all]
exports <- list()
for (g in names(export_map)) {
  q <- all_sequences[atom == g]
  # EX bez rekordow nie tworzy dodatkowego pliku. Puste atomy REF sa bledem.
  if (!length(q)) {
    if (g == "EX_predict_unknown") next
    stop("Pusta grupa: ",g)
  }
  fn <- unname(export_map[g])
  exports[[fn]] <- if (is.null(exports[[fn]])) q else c(exports[[fn]],q)
}
export_ids <- unlist(lapply(exports,names),use.names=FALSE)
stopifnot(!anyDuplicated(export_ids),setequal(export_ids,x$tool_id[x$keep]))
x$output_file <- NA_character_
x$fasta_order <- NA_integer_
for (fn in names(exports)) {
  ix <- match(names(exports[[fn]]),x$tool_id)
  stopifnot(!anyNA(ix))
  x$output_file[ix] <- fn
  x$fasta_order[ix] <- seq_along(ix)
}
export_counts <- data.frame(output_file=names(exports), n=as.integer(lengths(exports)))
stopifnot(sum(export_counts$n)==sum(x$keep))
# Polaczenie train z test/inference w jednym pliku nie zmienia kohort,
# ale taki plik NIE jest gotowym niezaleznym zbiorem treningowym/testowym.
for (fn in names(exports)) {
  co <- unique(x$final_cohort[x$output_file %in% fn])
  if (length(co)>1L && any(co %in% c("CP_train","ML_train")))
    warning("Plik ",fn," laczy kohorty: ",paste(co,collapse=", "),
            ". Przed treningiem/testem wybierz odpowiednie ID z legendy.",call.=FALSE)
}

# Audyt genow: nie jest to podzial grupowany genami, jak w V4.1.
gs <- lapply(sets, function(q) unique(na.omit(x$gene_id[match(names(q), x$ID)])))
gene_overlap <- do.call(rbind, lapply(combn(names(gs), 2, simplify=FALSE), function(p)
  data.frame(set1=p[1], set2=p[2], shared_gene_ids=length(intersect(gs[[p[1]]], gs[[p[2]]])))))
counts <- as.data.frame(table(cohort=x$final_cohort[x$keep], role=x$role[x$keep],
                              biological_group=x$biological_group[x$keep]), stringsAsFactors=FALSE)
counts <- counts[counts$Freq>0, , drop=FALSE]
names(counts)[names(counts)=="Freq"] <- "n"
print(counts, row.names=FALSE)
print(gene_overlap, row.names=FALSE)
print(table(x$final_status, useNA="ifany"))

# Najwazniejsze pliki: FASTA wedlug export_map + dataset_legend.tsv.
for (fn in names(exports)) write_fasta(exports[[fn]],file.path(out_dir,fn))
write_tsv(x, file.path(out_dir, "dataset_legend.tsv"))
# Male raporty i proweniencja, NIE dodatkowe kohorty FASTA.
write_tsv(counts, file.path(out_dir, "cohort_counts.tsv"))
write_tsv(validation, file.path(out_dir, "subset_validation.tsv"))
write_tsv(gene_overlap, file.path(out_dir, "gene_overlap.tsv"))
write_tsv(data.frame(path=c(ref_fasta, ref_gtf), md5=unname(tools::md5sum(c(ref_fasta, ref_gtf)))),
          file.path(out_dir, "input_checksums.tsv"))
config <- list(workflow="v4.1_split_only", organism=organism, assembly=assembly,
               reference_release=reference_release, prefix=prefix, ref_fasta=ref_fasta, ref_gtf=ref_gtf,
               ref_id_mode=ref_id_mode, extract_lnc=extract_lnc, ml_neg_mode=ml_neg_mode,
               seed=seed, RNGkind=RNGkind(), cp_stage_prop=cp_stage_prop, cp_tt_prop=cp_tt_prop,
               ml_tt_prop=ml_tt_prop, max_n_cp=max_n_cp, max_n_ml=max_n_ml,
               balance_train=balance_train, dedup_mode=dedup_mode,
               exclude_length_mismatch=exclude_length_mismatch, pc_biotypes=pc_biotypes,
               lncrna_biotypes=lncrna_biotypes, all_ncrna_biotypes=all_ncrna_biotypes)
config$workflow_variant <- workflow_variant
config$cohort_fasta_files <- names(exports)
config$export_map <- export_map
config$assembly_accession <- assembly_accession
write_tsv(export_counts,file.path(out_dir,"export_counts.tsv"))
config$genome_engine <- genome_engine
config["genome_fasta"] <- list(genome_fasta)
config$calc_kmers <- calc_kmers
dput(config, file=file.path(out_dir, "run_config.R"))
capture.output(sessionInfo(), file=file.path(out_dir, "sessionInfo.txt"))
print(export_counts,row.names=FALSE)
cat("Czas od importu do eksportu (s):", round(proc.time()[["elapsed"]]-t0, 2), "\n")


# 08. PRZYKLADY DALSZEJ PRACY (nie wykonuja sie automatycznie) -------------------
# Pliki sa zapisane wedlug export_map; nie losuj ponownie.
# Uwaga: pos/neg to konwencja CodPod. Narzedzie CP moze uznawac PC za positive.
# Jezeli korzystasz z gotowego modelu CP, plik CP_train nie musi sluzyc do
# treningu. Nie przenos go automatycznie do testu; zachowaj ustalony protokol.
# Po predykcji (przyklad gdy tab_cp ma kolumny tool_id i cp_score):
# stopifnot(!anyDuplicated(tab_cp$tool_id), all(tab_cp$tool_id %in% x$tool_id[x$keep]))
# x$cp_score <- tab_cp$cp_score[match(x$tool_id, tab_cp$tool_id)]
# ML_train <- x[x$final_cohort %in% "ML_train", ]
# ML_test  <- x[x$final_cohort %in% "ML_test", ]
# Cechy osoby 1: po record_id w OBRĘBIE tego samego organizmu/assembly/release;
# przed polaczeniem sprawdz input_checksums.tsv, unikalnosc kluczy i zgodnosc ID.
# Nie uzywaj ID, tool_id, biotypu, kohorty ani roli jako predyktorow biologicznych.


# 09. KONTROLA WYNIKOW --------------------------------------------------------
# View otwiera tabele w sesji interaktywnej RStudio. W Rscript pozostaje print.
if (interactive()) {
  View(counts)
  View(export_counts)
  View(validation)
  View(gene_overlap)
  View(coverage)
}
cat("\n===== LICZEBNOSCI KOHORT =====\n")
print(counts)
cat("\n===== PODZIAL NA KLASY =====\n")
print(xtabs(n ~ cohort + role, data = counts))
cat("\n===== PODZIAL NA GRUPY BIOLOGICZNE =====\n")
print(xtabs(n ~ cohort + biological_group, data = counts))
cat("\n===== ROZLACZNOSC KOHORT =====\n")
print(validation)
stopifnot(all(validation$shared_ids == 0), all(validation$shared_sequences == 0))
cat("\n===== WSPOLNE GENY =====\n")
print(gene_overlap)
cat("\n===== POKRYCIE FASTA/GTF =====\n")
print(coverage)
cat("\n===== STATUS WSZYSTKICH TRANSKRYPTOW =====\n")
print(table(x$final_status, useNA = "ifany"))
# Wykres rzeczywistych liczebnosci, nie symulacji. EX = unknown (szary).
tab <- xtabs(n ~ role + cohort, data = counts)
cohort_order <- intersect(c("CP_train", "CP_test", "ML_train", "ML_test", "EX_predict"), colnames(tab))
tab <- tab[, cohort_order, drop = FALSE]
role_order <- intersect(c("pos", "neg", "unknown"), rownames(tab))
tab <- tab[role_order, , drop = FALSE]
plot_cohorts <- function() {
  cols <- c(neg = "#5687bd", pos = "#29936d", unknown = "#8b949e")[rownames(tab)]
  totals <- colSums(tab)
  mid <- barplot(tab, col = cols, beside = FALSE, border = NA,
                 main = "Dataset composition", ylab = "Number of transcripts",
                 ylim = c(0, max(1, totals) * 1.23),
                 legend.text = rownames(tab), args.legend = list(x = "topleft", bty = "n", cex = .8))
  bottom <- rep(0, ncol(tab))
  for (i in seq_len(nrow(tab))) {
    positive <- tab[i, ] > 0
    text(mid[positive], (bottom + tab[i, ]/2)[positive],
         labels = format(tab[i, positive], big.mark = " ", scientific = FALSE, trim = TRUE),
         col = "white", cex = .78)
    bottom <- bottom + tab[i, ]
  }
  text(mid, totals, labels = format(totals, big.mark = " ", scientific = FALSE, trim = TRUE), pos = 3, cex = .85)
}
png(file.path(out_dir, "cohort_composition.png"), width = 1400, height = 850, res = 140)
tryCatch(plot_cohorts(), finally = dev.off())
if (interactive()) plot_cohorts()
cat("\n===== PLIKI FASTA =====\n")
print(export_counts,row.names=FALSE)
cat("\n===== KONTROLA ZAKONCZONA =====\n")
cat("Raporty i wykres: ", normalizePath(out_dir), "\n")
