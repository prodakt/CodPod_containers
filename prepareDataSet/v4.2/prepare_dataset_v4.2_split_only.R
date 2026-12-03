# ============================================================================
# CodPod | prepare_dataset_v4.2_split_only.R
# Lekki workflow do podzialu sekwencji: REF-only, nowy Ensembl, dwa FASTA + pelna legenda.
# Rozszerzenie: opcjonalny EX FASTA/GTF oraz elastyczny eksport.
# Korzysta z niezmienionego rdzenia V4.1 oraz nowych pomocniczych funkcji V4.2.
# Wspolny rdzen podzialu; opcjonalna charakterystyka zalezy od wybranego wariantu.
# Eksport elastyczny: osiem grup REF; dowolne laczenie bez ponownego losowania.
# Nie trenuje modeli CP/ML i nie wykonuje predykcji.
# ============================================================================
# WYMAGANIA: w sesji sa juz definicje funkcji pomocniczych oraz slowniki
# biotypow z V4.1. NIE wykonuj source(calego prepare_dataset_v4.1.R), bo
# uruchomi caly pipeline. Wczytaj same definicje i slowniki (patrz sekcja 00).
# Uruchamiaj dla jednego organizmu i jednego wydania/assembly na raz.
# Wszystkie osoby korzystaja z identycznych plikow REF i normalizacji ID.

# 00. KONFIGURACJA ------------------------------------------------------------
# Przyklad: Ensembl geneset myszy. Zmien sciezki, gatunek, wydanie,
# assembly i prefix dla KAZDEGO organizmu. Wartosci nie sa automatycznie
# odczytywane z plikow: sprawdz metadane pobranego geneset.
# Najpierw: source("prepare_dataset_v4.1_functions.R", encoding="UTF-8")
# Inspector: porownaj ID exact/ensembl, sprawdz biotypy i dlugosci przed splitem.
# Ustawienia wygenerowane w kalkulatorze CodPod V4.2
ref_fasta <- c(
  "Mus_musculus.GRCm39.cdna.all.fa.gz",
  "Mus_musculus.GRCm39.ncrna.fa.gz"
)
ref_gtf <- "Mus_musculus.GRCm39.115.gtf.gz"
ex_file <- c("super_transcriptome.fa")
ex_gtf <- "super_merged.gtf"
# ID EX: exact dla MSTRG.1.1; nie zmieniaj bez kontroli ID.
ex_id_mode <- "exact"
ex_scope <- "whole_transcriptome"
organism <- "Mus musculus"
assembly <- "GRCm39"
assembly_accession <- ""
reference_release <- "Ensembl 115"
prefix <- "Mus_GRCm39_115"
# ID REF: ensembl usuwa tylko wersje ENS...T; exact zachowuje sufiksy.
ref_id_mode <- "ensembl"
# Nowy, pusty katalog wynikowy; nie nadpisuj poprzedniej analizy.
out_dir <- "Mus_GRCm39_115_strict_v42"

# A1/A2: TRUE (ML lncRNA); B: FALSE (ML wszystkie NC).
extract_lnc <- TRUE
# A1: tylko PC; A2: PC + inne NC jako negatywne ML.
ml_neg_mode <- "cds_only"
# Seed utrwala podzial przy identycznym wejsciu i ustawieniach.
seed <- 123L
# Czesc puli REF przeznaczona do etapu CP; reszta do ML.
cp_stage_prop <- 0.4
# Udzial treningu w CP, reszta jest testem.
cp_tt_prop <- 0.8
# Udzial treningu w ML, reszta jest testem.
ml_tt_prop <- 0.75
# Limit na role PC/NC w CP lacznie train+test, nie na cala kohorte.
max_n_cp <- 10000
# Limit na role ML lacznie train+test.
max_n_ml <- 20000
# Balansuje wylacznie kohorty treningowe.
balance_train <- TRUE
exclude_length_mismatch <- TRUE
dedup_mode <- "exact_seq"

# Jawne slowniki biologiczne — zapisane rowniez w run_config.R
pc_biotypes <- c("protein_coding")
lncrna_biotypes <- c("lncRNA")
short_ncrna_biotypes <- c("miRNA", "snRNA", "snoRNA", "rRNA", "sRNA", "scaRNA", "scRNA", "misc_RNA", "ribozyme", "vault_RNA", "Y_RNA", "Mt_rRNA", "Mt_tRNA", "tRNA")
all_ncrna_biotypes <- unique(c(lncrna_biotypes, short_ncrna_biotypes))
stopifnot(!length(intersect(pc_biotypes, all_ncrna_biotypes)), !length(intersect(lncrna_biotypes, short_ncrna_biotypes)))


workflow_variant <- "minimal"
genome_engine <- "none"
genome_fasta <- NULL
calc_kmers <- FALSE
progress_enabled <- TRUE


# Jednostka losowania i format duzych tabel.
split_unit <- "transcript"
large_format <- "tsv.gz"

# Konfiguracja eksportu: ten sam plik dla wielu atomow = polaczenie.
export_map <- c(
  CP_train_neg = "CP_train_PC.fa.gz",
  CP_train_pos = "CP_train_NC.fa.gz",
  CP_test_neg = "2CPredict.fa.gz",
  CP_test_pos = "2CPredict.fa.gz",
  ML_train_neg = "2CPredict.fa.gz",
  ML_train_pos = "2CPredict.fa.gz",
  ML_test_neg = "2CPredict.fa.gz",
  ML_test_pos = "2CPredict.fa.gz",
  EX_predict_unknown = "2CPredict.fa.gz"
)

preflight_only <- TRUE
reference_profile <- "classic"

# 00A. DIAGNOSTYKA ID, KLASY I PODZIAL (V4.2) -------------------------------
# Porownaj tryby na surowych naglowkach. Nie zmieniaj trybu automatycznie:
# usuniecie wersji moze scalic rozne rekordy. MSTRG.1.1 musi pozostac bez zmian.
codpod_id_check <- function(headers, raw_gtf, selected, src) {
  raw_gtf <- unique(raw_gtf[!is.na(raw_gtf) & nzchar(raw_gtf)])
  # Kazdy tryb oceniamy na tych samych surowych identyfikatorach.
  scores <- do.call(rbind,lapply(c("exact","ensembl"),function(mode) {
    f <- extract_transcript_ids(headers,mode); g <- extract_transcript_ids(raw_gtf,mode)
    data.frame(source=src,mode=mode,matched=length(intersect(f,g)),
      fasta_n=length(unique(f)),gtf_n=length(unique(g)),
      fasta_collisions=anyDuplicated(f)>0L,gtf_collisions=anyDuplicated(g)>0L)
  }))
  print(scores,row.names=FALSE)
  # Zatrzymaj analize przy zerowej zgodnosci lub kolizji w wybranym trybie.
  a <- scores[scores$mode==selected,]; b <- scores[scores$mode!=selected,]
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(a$matched==0L || a$fasta_collisions || a$gtf_collisions)
    # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
    stop("PREFLIGHT FAIL: ",src," ID mode=",selected,"; porownaj tabele. Alternatywa ",b$mode,
      " ma ",b$matched," wspolnych ID. Zmien odpowiedni ref_id_mode/ex_id_mode i uruchom od poczatku.",call.=FALSE)
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(b$matched>a$matched && !b$fasta_collisions && !b$gtf_collisions)
    # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
    warning("Tryb ",b$mode," daje wiecej dopasowan dla ",src,". Sprawdz Inspector i wersje.",call.=FALSE)
  invisible(scores)
}
# Klasa jest oparta o biotyp TRANSKRYPTU; nie o gen, ORF ani nazwe pliku.
codpod_raw_class <- function(b) {
  ans <- rep("ambiguous",length(b)); ans[is.na(b)|!nzchar(b)] <- "annotation_missing"
  ans[b %in% pc_biotypes] <- "cds"; ans[b %in% lncrna_biotypes] <- "lnc_ext"
  ans[b %in% short_ncrna_biotypes] <- "nc"
  ans
}
# Kontrola jawnych etykiet: B dopuszcza lncRNA w polu NC; A wymaga rozdzielenia.
codpod_label_conflict <- function(hint, expected, extract_lnc) {
  !is.na(hint) & hint %in% c("cds","lnc_ext","nc") &
    !(hint==expected | (!extract_lnc & hint=="nc" & expected=="lnc_ext"))
}
# Rejestr czasu od poczatku wywolania. Zapisujemy zmierzone etapy, nie szacunkowe ETA.
codpod_times <- new.env(parent=emptyenv()); codpod_times$last <- proc.time()[["elapsed"]]
codpod_times$rows <- data.frame(stage=character(),elapsed_s=numeric())
# Funkcja codpod_tick: argumenty sa danymi lokalnymi; wynik sluzy kolejnym operacjom.
codpod_tick <- function(stage) {
  now <- proc.time()[["elapsed"]]
  codpod_times$rows <- rbind(codpod_times$rows,data.frame(stage=stage,elapsed_s=now-codpod_times$last))
  codpod_times$last <- now
  invisible(NULL)
}
# Eksport duzych tabel: domyslnie TSV jak w V4.1; gzip lub RDS oszczedza miejsce.
codpod_write_large <- function(x,path,format) {
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(format=="tsv") {
    write_tsv(x,path)
  } else if(format=="tsv.gz") {
    con <- gzfile(paste0(path,".gz"),open="wt",encoding="UTF-8")
    on.exit(close(con),add=TRUE)
    write.table(x,con,sep="\t",row.names=FALSE,quote=TRUE,na="NA")
  } else if(format=="rds") saveRDS(x,sub("[.]tsv$",".rds",path))
  else stop("Nieznany format eksportu.")
}
# Podzial genowy: wszystkie izoformy danego gene_id moga trafic tylko do jednej
# z czterech kohort. Proporcje sa oczekiwane, nie gwarantowane. EX pozostaje inference.
# Wymagamy znanego gene_id dla kazdego kwalifikowanego REF; nie udajemy niezaleznosci.
codpod_split <- function(df,prefix="Species",seed=123,cp_stage_prop=.5,cp_tt_prop=.8,ml_tt_prop=.8,
                           max_n_cp=Inf,max_n_ml=Inf,balance_train=TRUE,ml_neg_mode="cds_only",
                           extract_lnc=attr(df,"extract_lnc"), split_unit="transcript", gene_ids=NULL) {
  ml_neg_mode <- match.arg(ml_neg_mode,c("cds_only","cds_and_nc_other"))
  props <- c(cp_stage_prop,cp_tt_prop,ml_tt_prop)
  # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
  stopifnot(all(is.finite(props)&props>0&props<1),all(c(max_n_cp,max_n_ml)>0),
            all(c(max_n_cp,max_n_ml)==floor(c(max_n_cp,max_n_ml))),
            is.logical(extract_lnc),length(extract_lnc)==1L,!is.na(extract_lnc),
            is.logical(balance_train),length(balance_train)==1L,!is.na(balance_train))
  expected <- if(extract_lnc) c("cds","lnc","nc_other","ex") else c("cds","nc","ex")
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(!all(df$class %in% expected)) stop("Niezgodna sciezka A/B.")
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(!all(c("cds",if(extract_lnc) "lnc" else "nc") %in% df$class)) stop("Brak wymaganej klasy. Wybierz recznie inna sciezke lub dane.")
  set.seed(seed)
  df$ID <- ave(df$class,df$class,FUN=function(x) paste(prefix,x,sprintf("%07d",seq_along(x)),sep="_"))
  df$stage <- ifelse(df$class=="ex","inference",NA_character_)
  df$tt_set <- ifelse(df$class=="ex","predict",NA_character_)
  df$keep <- TRUE; df$role <- ifelse(df$class=="ex","unknown",NA_character_)
  df$drop_reason <- NA_character_
  # Funkcja split_exact: argumenty sa danymi lokalnymi; wynik sluzy kolejnym operacjom.
  split_exact <- function(n,labels,prop) {
    # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
    if(n==0L) return(character())
    n1 <- round(n*prop); sample(c(rep(labels[1],n1),rep(labels[2],n-n1)))
  }
  # Wariant genowy: losujemy geny, nie pojedyncze transkrypty.
  if(split_unit=="gene") {
    ref <- which(df$class!="ex")
    # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
    if(length(gene_ids)!=nrow(df) || anyNA(gene_ids[ref]) || any(!nzchar(gene_ids[ref])))
      # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
      stop("Gene-level split wymaga gene_id dla wszystkich kwalifikowanych REF. Sprawdz GTF.")
    genes <- sort(unique(gene_ids[ref]))
    probs <- c(cp_stage_prop*cp_tt_prop,cp_stage_prop*(1-cp_tt_prop),
               (1-cp_stage_prop)*ml_tt_prop,(1-cp_stage_prop)*(1-ml_tt_prop))
    # Probujemy maksymalnie 100 deterministycznych losowan, aby kazda kohorta
    # zawierala obie wymagane klasy. Nie przenosimy pojedynczych izoform.
    success <- FALSE
    # Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
    for(attempt in seq_len(100L)) {
      assignment <- sample.int(4L,length(genes),replace=TRUE,prob=probs)
      j <- assignment[match(gene_ids[ref],genes)]
      valid <- vapply(1:4,function(k) {
        cls <- df$class[ref[j==k]]
        "cds" %in% cls && (if(extract_lnc) {
          # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
          if(k<=2) any(c("lnc","nc_other") %in% cls) else "lnc" %in% cls
        } else "nc" %in% cls)
      },logical(1))
      # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
      if(all(valid)) { success <- TRUE; break }
    }
    # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
    if(!success) stop("Nie udalo sie uzyskac obu klas w kazdej kohorcie genowej; zmien proporcje lub dane.")
    df$stage[ref] <- c("cp","cp","ml","ml")[j]
    df$tt_set[ref] <- c("train","test","train","test")[j]
  } else if(split_unit=="transcript") {
  # Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
  for(cl in setdiff(unique(df$class),"ex")) {
    i <- which(df$class==cl); df$stage[i] <- split_exact(length(i),c("cp","ml"),cp_stage_prop)
    # Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
    for(st in c("cp","ml")) {
      j <- i[df$stage[i]==st]; p <- if(st=="cp") cp_tt_prop else ml_tt_prop
      df$tt_set[j] <- split_exact(length(j),c("train","test"),p)
    }
  }
  } else stop("Nieznana jednostka podzialu.")
  df$cohort <- ifelse(df$class=="ex","ex_inference",paste(df$class,df$stage,df$tt_set,sep="_"))
  df$role[df$class=="cds"] <- "neg"
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(extract_lnc) {
    df$role[df$stage=="cp" & df$class %in% c("lnc","nc_other")] <- "pos"
    df$role[df$stage=="ml" & df$class=="lnc"] <- "pos"
    i <- which(df$stage=="ml" & df$class=="nc_other")
    # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
    if(ml_neg_mode=="cds_only") {df$keep[i]<-FALSE; df$drop_reason[i]<-"ml_nc_other_excluded"} else df$role[i]<-"neg"
  } else df$role[df$class=="nc"] <- "pos"
  # Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
  for(st in c("cp","ml")) {
    limit <- if(st=="cp") max_n_cp else max_n_ml; p <- if(st=="cp") cp_tt_prop else ml_tt_prop
    # Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
    for(tt in c("train","test")) {
      # Limit na role: test otrzymuje reszte po train, bez bledu 1999 zamiast 2000.
      lim <- if(is.infinite(limit)) Inf else if(tt=="train") floor(limit*p+1e-8) else limit-floor(limit*p+1e-8)
      pos <- which(df$stage==st & df$tt_set==tt & df$role=="pos" & df$keep)
      neg <- which(df$stage==st & df$tt_set==tt & df$role=="neg" & df$keep)
      target <- if(tt=="train" && balance_train) min(length(pos),length(neg),lim) else min(max(length(pos),length(neg)),lim)
      # Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
      for(i in list(pos,neg)) if(length(i)>target) {
        drop <- i[sample.int(length(i),length(i)-target)]
        df$keep[drop] <- FALSE; df$drop_reason[drop] <- "cap_or_balance"
      }
    }
  }
  # Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
  for(st in c("cp","ml")) for(tt in c("train","test")) {
    roles <- df$role[df$stage==st & df$tt_set==tt & df$keep]
    # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
    if(!all(c("pos","neg") %in% roles)) stop("Pusta klasa w ",st,"_",tt,". Zmien proporcje/limity/dane.")
  }
  # Sprawdz rozlacznosc genow jeszcze przed zwroceniem obiektu i przed eksportem.
  if(split_unit=="gene") {
    i <- which(df$class!="ex")
    pairs <- unique(data.frame(gene=gene_ids[i],cohort=paste(df$stage[i],df$tt_set[i],sep="_")))
    stopifnot(!anyDuplicated(pairs$gene))
  }
  all_seqs <- DNAStringSet(df$seq_char); names(all_seqs) <- df$ID; df$seq_char <- NULL
  list(seqs=all_seqs,legend=df)
}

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
# Warunek: if (length(missing_fun); wykonaj blok tylko po jego spelnieniu.
if (length(missing_fun)) stop("Wczytaj funkcje V4.1: ", paste(missing_fun, collapse=", "))
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(exists("pc_biotypes"), exists("lncrna_biotypes"), exists("all_ncrna_biotypes"),
          !length(intersect(pc_biotypes, all_ncrna_biotypes)),
          all(lncrna_biotypes %in% all_ncrna_biotypes),
          length(prefix)==1L, grepl("^[A-Za-z0-9_]+$", prefix))
# 00P. PREFLIGHT: pliki, uprawnienia, formaty ---------------------------------
input_paths <- c(ref_fasta, ref_gtf,ex_file,ex_gtf)
# Warunek: if (length(genome_fasta); wykonaj blok tylko po jego spelnieniu.
if (length(genome_fasta)) input_paths <- c(input_paths, genome_fasta)
# Warunek: if (genome_engine == "rsamtools"); wykonaj blok tylko po jego spelnieniu.
if (genome_engine == "rsamtools") {
  input_paths <- c(input_paths, paste0(genome_fasta, ".fai"))
  # Warunek: if (grepl("[.](gz|bgz); wykonaj blok tylko po jego spelnieniu.
  if (grepl("[.](gz|bgz)$", genome_fasta, ignore.case=TRUE)) input_paths <- c(input_paths,paste0(genome_fasta,".gzi"))
}
invalid_paths <- input_paths[!file.exists(input_paths) | dir.exists(input_paths) | file.access(input_paths,4)!=0L]
# Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
if(length(invalid_paths)) stop("PREFLIGHT FAIL: brak dostepu do plikow: ",paste(invalid_paths,collapse=" | "),"; getwd()=",getwd(),call.=FALSE)
# Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
if(any(grepl("[.](cds|pep)([.]all)?[.](fa|fasta)([.](gz|bgz))?$|[.]dna(_sm|_rm)?[.]",basename(c(ref_fasta,ex_file)),ignore.case=TRUE)))
  # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
  stop("PREFLIGHT FAIL: FASTA transkryptow wyglada na CDS, bialka lub DNA genomowe. Uzyj pelnych transkryptow.",call.=FALSE)
# Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
if(!isTRUE(preflight_only) && dir.exists(out_dir) && length(list.files(out_dir,all.files=TRUE,no..=TRUE)))
  # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
  stop("PREFLIGHT FAIL: katalog wynikowy nie jest pusty. Wybierz inny out_dir.",call.=FALSE)
# Wykryj brak pakietow przed kosztownym importem lub zapisem kohort.
if(workflow_variant=="full" && !requireNamespace("ggplot2",quietly=TRUE)) stop("Full wymaga ggplot2.")
if(genome_engine=="rsamtools" && !requireNamespace("Rsamtools",quietly=TRUE)) stop("Brak Rsamtools.")
message("PREFLIGHT: pliki dostepne; sprawdzam import, klasy, QC i deduplikacje.")

# 01. IMPORT I KLUCZE ---------------------------------------------------------
t0 <- proc.time()[["elapsed"]]
ref_input <- read_reference_fastas(ref_fasta, ref_id_mode)
s <- ref_input$seqs
f <- data.frame(transcript_id=extract_transcript_ids(names(s), ref_id_mode),
                fasta_id=extract_transcript_ids(names(s), "exact"),
                original_header=names(s), fasta_files=ref_input$fasta_files,
                seq_length=width(s), has_fasta=TRUE, stringsAsFactors=FALSE)
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(!anyDuplicated(f$transcript_id), !anyNA(f$transcript_id))
anno_ref <- rtracklayer::import(ref_gtf, format="gtf")
ref_id_scores <- codpod_id_check(names(s),gtf_field(anno_ref,"transcript_id"),ref_id_mode,"reference")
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
print(coverage, row.names=FALSE)
# Warunek: if (reference_profile == "classic" && length(ref_fasta); wykonaj blok tylko po jego spelnieniu.
if (reference_profile == "classic" && length(ref_fasta)<2L) stop("PREFLIGHT FAIL: klasyczny Ensembl wymaga cDNA i ncRNA FASTA.",call.=FALSE)
tryCatch(check_reference_classes(coverage, extract_lnc),error=function(e) stop("PREFLIGHT FAIL: ",conditionMessage(e),"; sprawdz zrodlo danych, wersje ID i biotypy. Tabela coverage pozostaje w R.",call.=FALSE))

# 02. MINIMALNE QC: ZGODNOSC WERSJI I DLUGOSCI -------------------------------
# To jedyna kontrola struktury. Nie obliczamy biologicznych cech struktury.
# Sumujemy dlugosci UNIKALNYCH eksonow per transkrypt, tak jak V4.1.
# flat_exons() dodatkowo wykrywa nakladajace/przylegajace eksony.
ex <- get_exons_by_tx(anno_ref, ref_id_mode, engine="gtf")
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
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
message("QC: NA dlugosci oznacza brak podstaw do weryfikacji; przy wlaczonej kontroli nie trafia do treningu REF.")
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
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(identical(a$transcript_id, f$transcript_id))
raw_group <- ifelse(a$main_class=="protein_coding", "cds",
             ifelse(a$is_lncrna %in% TRUE, "lnc_ext",
             ifelse(a$main_class=="non_coding", "nc", a$main_class)))
bad_ref <- a$label_conflict | a$version_match %in% FALSE |
           (exclude_length_mismatch & !(a$length_match %in% TRUE))
raw_group[bad_ref] <- "annotation_missing"
input_records <- data.frame(record_id=a$record_id, source=a$source,
                            old_name=a$original_header, raw_group=raw_group,
                            is_lncrna=a$is_lncrna, seq_char=as.character(s),
                            stringsAsFactors=FALSE)
# GTF QC: adnotacja nie jest automatycznym filtrem EX ani etykieta treningowa.
annotation_qc_for <- function(fasta_ids, fasta_headers, fasta_lengths, annotation, mode, src) {
  gr <- rtracklayer::import(annotation, format="gtf")
  id_scores <- codpod_id_check(fasta_headers,gtf_field(gr,"transcript_id"),mode,src)
  m <- get_tx_meta(gr, mode)
  e <- get_exons_by_tx(gr, mode, engine="gtf")
  z <- flat_exons(e)
  total <- rowsum(matrix(as.double(width(z$z)), ncol=1L), z$owner, reorder=TRUE)
  lens <- rep(NA_real_,length(e)); lens[as.integer(rownames(total))] <- total[,1L]
  f <- data.frame(transcript_id=fasta_ids, fasta_id=extract_transcript_ids(fasta_headers,"exact"), seq_length=fasta_lengths, stringsAsFactors=FALSE)
  ids <- union(fasta_ids,m$transcript_id)
  q <- join_by_tx(join_by_tx(data.frame(transcript_id=ids),f),m)
  q$source <- src; q$record_id <- paste(src,ids,sep="::")
  q$has_fasta <- ids %in% fasta_ids; q$has_gtf <- ids %in% m$transcript_id
  q$tx_length <- lens[match(ids,names(e))]
  q$length_match <- ifelse(is.na(q$seq_length)|is.na(q$tx_length),NA,q$seq_length==q$tx_length)
  # Funkcja version: argumenty sa danymi lokalnymi; wynik sluzy kolejnym operacjom.
  version <- function(v) ifelse(grepl("^ENS[A-Z]*T[0-9]+[.][0-9]+$",v),sub("^.*[.]","",v),NA_character_)
  fv <- version(q$fasta_id); gv <- q$transcript_version; gv[is.na(gv)] <- version(q$gtf_transcript_id)[is.na(gv)]
  q$version_match <- ifelse(is.na(fv)|is.na(gv),NA,fv==gv)
  q$annotation_status <- ifelse(!q$has_gtf,"annotation_missing",ifelse(!q$has_fasta,"fasta_missing","matched"))
  cv <- calc_fasta_coverage(f,m,src)
  print(cv,row.names=FALSE); print(table(q$annotation_status,useNA="ifany")); print(table(q$length_match,useNA="ifany"))
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(!any(q$has_fasta & q$has_gtf)) stop("PREFLIGHT FAIL: brak wspolnych ID FASTA/GTF: ",src,call.=FALSE)
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(any(q$length_match %in% FALSE)) warning("Niezgodne dlugosci FASTA/GTF: ",src,". Raport QC; sprawdz przed interpretacja cech.",call.=FALSE)
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(any(q$version_match %in% FALSE)) warning("Niezgodne wersje FASTA/GTF: ",src,call.=FALSE)
  list(qc=q,coverage=cv,id_scores=id_scores)
}
# EX: niezalezna przestrzen ID, zawsze unknown, rowniez gdy ma GTF.
if(length(ex_gtf) && !length(ex_file)) stop("EX GTF wymaga EX FASTA.")
# Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
if(length(ex_file)) {
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(anyDuplicated(normalizePath(c(ref_fasta,ex_file),mustWork=TRUE))) stop("Ten sam plik FASTA REF/EX.")
  ex_input <- read_reference_fastas(ex_file,ex_id_mode)
  es <- ex_input$seqs
  ef <- data.frame(transcript_id=extract_transcript_ids(names(es),ex_id_mode),fasta_id=extract_transcript_ids(names(es),"exact"),original_header=names(es),fasta_files=ex_input$fasta_files,seq_length=width(es),has_fasta=TRUE,stringsAsFactors=FALSE)
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(length(ex_gtf)) {
    er <- annotation_qc_for(ef$transcript_id,ef$original_header,ef$seq_length,ex_gtf,ex_id_mode,"experimental")
    coverage <- rbind(coverage,er$coverage)
    eq <- er$qc
    eq$length_difference <- eq$seq_length-eq$tx_length
    eq <- join_by_tx(eq,ef[,c("transcript_id","original_header","fasta_files")])
  } else {
    eq <- ef; eq$source <- "experimental"; eq$record_id <- paste("experimental",eq$transcript_id,sep="::");eq$has_gtf <- FALSE;eq$annotation_status <- "annotation_missing"
  }
  eq$main_class <- "unknown";eq$biological_group <- "unknown";eq$is_lncrna <- NA;eq$label_conflict <- FALSE
  # Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
  for(nm in setdiff(names(x),names(eq))) eq[[nm]] <- NA
  # Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
  for(nm in setdiff(names(eq),names(x))) x[[nm]] <- NA
  x <- rbind(x,eq[,names(x),drop=FALSE])
  input_records <- rbind(input_records,data.frame(record_id=paste("experimental",ef$transcript_id,sep="::"),source="experimental",old_name=ef$original_header,raw_group="ex",is_lncrna=NA,seq_char=as.character(es),stringsAsFactors=FALSE))
  rm(ex_input,es)
}
# Dokladnie identyczne sekwencje: jedna kopia; konflikt PC/NC: wykluczenie.
# lnc_ext ma priorytet nad nc (zachowana polityka V4.1, nie dowod biologiczny).
dane_surowe <- load_and_dedup(df=input_records, extract_lnc=extract_lnc, dedup_mode=dedup_mode)
audit <- attr(dane_surowe, "dedup_audit")
inspect_counts(dane_surowe)

# 05. PODZIAL NA CZTERY KOHORTY ----------------------------------------------
# Funkcja jest ta sama co w V4.1: stratyfikacja po klasie, potem train/test,
# limity na role i balansowanie train. Nie wykonujemy ponownego losowania.
codpod_tick("import_qc_dedup")
wynik <- codpod_split(df=dane_surowe, prefix=prefix, seed=seed,
                       cp_stage_prop=cp_stage_prop, cp_tt_prop=cp_tt_prop,
                       ml_tt_prop=ml_tt_prop, max_n_cp=max_n_cp, max_n_ml=max_n_ml,
                       balance_train=balance_train, ml_neg_mode=ml_neg_mode,
                       extract_lnc=extract_lnc, split_unit=split_unit, gene_ids=x$gene_id[match(dane_surowe$record_id,x$record_id)])
sets <- list(CP_train=extract_subset(wynik, "cp", "train"),
             CP_test=extract_subset(wynik, "cp", "test"),
             ML_train=extract_subset(wynik, "ml", "train"),
             ML_test=extract_subset(wynik, "ml", "test"))
# Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
if(length(ex_file)) sets$EX_predict <- extract_subset(wynik,"inference")
validation <- validate_subsets(sets)
codpod_tick("split_validation")
print(validation)
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(all(validation$shared_ids==0), all(validation$shared_sequences==0),
          all(vapply(sets, function(q) anyDuplicated(as.character(q))==0L, logical(1))))


# PREFLIGHT: rzeczywisty podzial kontrolny, nie symulacja przegladarkowa.
preflight_counts <- with(wynik$legend[wynik$legend$keep %in% TRUE, , drop=FALSE], table(stage, tt_set, role))
print(preflight_counts)
print(validation)
message("PREFLIGHT PASS: podzial zawiera obie klasy, brak identycznych sekwencji pomiedzy kohortami.")
# Warunek: if (isTRUE(preflight_only); wykonaj blok tylko po jego spelnieniu.
if (isTRUE(preflight_only)) {
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(interactive()) { View(as.data.frame(preflight_counts)); View(coverage); if(length(ex_gtf)) View(er$qc) }
  message("Tryb kontrolny zakonczony. Nie zapisano FASTA/raportow. Ustaw preflight_only <- FALSE i uruchom od poczatku.")
} else {
  dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
  # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
  stopifnot(dir.exists(out_dir), file.access(out_dir,2)==0L)
  write_tsv(coverage,file.path(out_dir,"fasta_gtf_coverage.tsv"))
  write_tsv(if(length(ex_gtf)) rbind(ref_id_scores,er$id_scores) else ref_id_scores,file.path(out_dir,"id_mode_comparison.tsv"))
  # Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
  if(length(ex_gtf)) write_tsv(er$qc,file.path(out_dir,"experimental_annotation_qc.tsv"))
# 06. PELNA LEGENDA: KAZDY TRANSKRYPT, TAKZE ODRZUCONY -------------------------
# Zachowujemy ID V4.1, record_id do laczenia cech, wersje ID i przyczyne QC.
# ID jest przydzielany przez split tylko rekordom po deduplikacji;
# record_id istnieje dla kazdego ID z unii FASTA/GTF.
L <- wynik$legend
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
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
# Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
for (nm in c("ID", "stage", "tt_set", "role", "cohort", "drop_reason")) x[[nm]] <- L[[nm]][ik]
x$keep <- L$keep[ik] %in% TRUE
x$assigned_cohort <- NA_character_
assigned <- !is.na(x$stage) & !is.na(x$tt_set)
x$assigned_cohort[assigned] <- paste(toupper(x$stage[assigned]), x$tt_set[assigned], sep="_")
# assigned_cohort to przydzial przed limitami, final_cohort tylko zachowane.
x$assigned_cohort[x$stage %in% "inference"] <- "EX_predict"
x$final_cohort <- ifelse(x$keep, x$assigned_cohort, NA_character_)
x$final_status <- ifelse(!x$has_fasta, "no_fasta",
                   ifelse(x$keep, "kept", ifelse(!is.na(x$drop_reason), x$drop_reason, x$dedup_reason)))
# Jawne powody QC; dedup_reason pozostaje dokladnie taki, jak zwrocila V4.1.
x$qc_length_failed <- x$source=="reference" & x$has_fasta & exclude_length_mismatch & !(x$length_match %in% TRUE)
x$qc_version_failed <- x$source=="reference" & x$version_match %in% FALSE
# Neutralne ID w nowych FASTA: V4.1 ID zawiera klase (np. Mus_lnc_...).
# Nie podajemy jej predyktorom w naglowku. Mapowanie tool_id <-> ID i record_id
# pozostaje w tabeli. Numer jest unikalny w danym przebiegu, nie jest stalym
# biologicznym identyfikatorem. Nie lacz dwoch niezaleznych losowan po tool_id.
x$tool_id <- NA_character_
x$tool_id[x$keep] <- paste0(prefix, "_T", sprintf("%09d", seq_len(sum(x$keep))))
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(!anyDuplicated(x$record_id), !anyDuplicated(x$tool_id[x$keep]),
          !anyNA(x$final_status), sum(x$keep)==sum(lengths(sets)))

# EKSPORT ELASTYCZNY: kohorta + rola --------------------------------------------
# Podzial jest juz ustalony. Eksport nie losuje ani nie zmienia etykiet.
# Nazwy atomow sa stabilne: pos = NC (ML w A1/A2: lnc), neg = PC
# (ML w A2: PC + nc_other). Identyczna nazwa docelowa laczy atomy.
expected_groups <- as.vector(rbind(paste0(c("CP_train","CP_test","ML_train","ML_test"),"_neg"),
                                   paste0(c("CP_train","CP_test","ML_train","ML_test"),"_pos")))
# Warunek: if ("EX_predict" %in% names(sets); wykonaj blok tylko po jego spelnieniu.
if ("EX_predict" %in% names(sets)) expected_groups <- c(expected_groups,"EX_predict_unknown")
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(!anyDuplicated(names(export_map)), setequal(names(export_map), expected_groups),
          !anyNA(export_map), all(grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*[.]fa[.]gz$", export_map)),
          !anyDuplicated(tolower(unique(export_map))), all(nchar(export_map)<=200L),
          !any(grepl("^(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])[.]",export_map,ignore.case=TRUE)))
# Zachowujemy kolejnosc grup z mapy; kazda sekwencja ma dokladnie jeden plik.
x$export_group <- NA_character_
x$export_group[x$keep] <- paste(x$final_cohort[x$keep], x$role[x$keep], sep="_")
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(all(x$export_group[x$keep] %in% names(export_map)))
all_sequences <- do.call(c, unname(sets))
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(!anyDuplicated(names(all_sequences)), setequal(names(all_sequences),x$ID[x$keep]))
ix_all <- match(names(all_sequences), x$ID)
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(!anyNA(ix_all))
names(all_sequences) <- x$tool_id[ix_all]
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(!anyNA(names(all_sequences)), !anyDuplicated(names(all_sequences)))
atom <- x$export_group[ix_all]
exports <- list()
# Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
for (g in names(export_map)) {
  q <- all_sequences[atom == g]
  # EX bez rekordow nie tworzy dodatkowego pliku. Puste atomy REF sa bledem.
  if (!length(q)) {
    # Warunek: if (g == "EX_predict_unknown"); wykonaj blok tylko po jego spelnieniu.
    if (g == "EX_predict_unknown") next
    # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
    stop("Pusta grupa: ",g)
  }
  fn <- unname(export_map[g])
  exports[[fn]] <- if (is.null(exports[[fn]])) q else c(exports[[fn]],q)
}
export_ids <- unlist(lapply(exports,names),use.names=FALSE)
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(!anyDuplicated(export_ids),setequal(export_ids,x$tool_id[x$keep]))
x$output_file <- NA_character_
x$fasta_order <- NA_integer_
# Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
for (fn in names(exports)) {
  ix <- match(names(exports[[fn]]),x$tool_id)
  # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
  stopifnot(!anyNA(ix))
  x$output_file[ix] <- fn
  x$fasta_order[ix] <- seq_along(ix)
}
export_counts <- data.frame(output_file=names(exports), n=as.integer(lengths(exports)))
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(sum(export_counts$n)==sum(x$keep))
# Polaczenie train z test/inference w jednym pliku nie zmienia kohort,
# ale taki plik NIE jest gotowym niezaleznym zbiorem treningowym/testowym.
for (fn in names(exports)) {
  co <- unique(x$final_cohort[x$output_file %in% fn])
  # Warunek: if (length(co); wykonaj blok tylko po jego spelnieniu.
  if (length(co)>1L && any(co %in% c("CP_train","ML_train")))
    # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
    warning("Plik ",fn," laczy kohorty: ",paste(co,collapse=", "),
            ". Przed treningiem/testem wybierz odpowiednie ID z legendy.",call.=FALSE)
}

# Audyt genow: nie jest to podzial grupowany genami, jak w V4.1.
gs <- lapply(sets[1:4], function(q) unique(na.omit(x$gene_id[match(names(q), x$ID)])))
gene_overlap <- do.call(rbind, lapply(combn(names(gs), 2, simplify=FALSE), function(p)
  data.frame(set1=p[1], set2=p[2], shared_gene_ids=length(intersect(gs[[p[1]]], gs[[p[2]]])))))
counts <- as.data.frame(table(cohort=x$final_cohort[x$keep], role=x$role[x$keep],
                              biological_group=x$biological_group[x$keep]), stringsAsFactors=FALSE)
counts <- counts[counts$Freq>0, , drop=FALSE]
names(counts)[names(counts)=="Freq"] <- "n"
print(counts, row.names=FALSE)
# Warunek: sprawdz zalozenie ponizej; blok wykonuje sie tylko gdy jest spelnione.
if(split_unit=="gene") stopifnot(all(gene_overlap$shared_gene_ids==0))
print(gene_overlap, row.names=FALSE)
print(table(x$final_status, useNA="ifany"))

# Najwazniejsze pliki: FASTA wedlug export_map + dataset_legend.tsv.
for (fn in names(exports)) write_fasta(exports[[fn]],file.path(out_dir,fn))
write_tsv(x, file.path(out_dir, "dataset_legend.tsv"))
# Male raporty i proweniencja, NIE dodatkowe kohorty FASTA.
write_tsv(counts, file.path(out_dir, "cohort_counts.tsv"))
write_tsv(validation, file.path(out_dir, "subset_validation.tsv"))
write_tsv(gene_overlap, file.path(out_dir, "gene_overlap.tsv"))
write_tsv(data.frame(path=input_paths, md5=unname(tools::md5sum(input_paths))),
          file.path(out_dir, "input_checksums.tsv"))
config <- list(workflow="v4.1_split_only", organism=organism, assembly=assembly,
               reference_release=reference_release, prefix=prefix, ref_fasta=ref_fasta, ref_gtf=ref_gtf,
               ref_id_mode=ref_id_mode, extract_lnc=extract_lnc, ml_neg_mode=ml_neg_mode,
               seed=seed, RNGkind=RNGkind(), cp_stage_prop=cp_stage_prop, cp_tt_prop=cp_tt_prop,
               ml_tt_prop=ml_tt_prop, max_n_cp=max_n_cp, max_n_ml=max_n_ml,
               balance_train=balance_train, dedup_mode=dedup_mode,
               exclude_length_mismatch=exclude_length_mismatch, pc_biotypes=pc_biotypes,
               lncrna_biotypes=lncrna_biotypes, all_ncrna_biotypes=all_ncrna_biotypes)
config$split_unit <- split_unit
config$large_format <- large_format
config$workflow_variant <- workflow_variant
config["ex_file"] <- list(ex_file)
config["ex_gtf"] <- list(ex_gtf)
config$ex_id_mode <- ex_id_mode
config$ex_scope <- ex_scope
config$reference_profile <- reference_profile
config$preflight_only <- preflight_only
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
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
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
# Funkcja plot_cohorts: argumenty sa danymi lokalnymi; wynik sluzy kolejnym operacjom.
plot_cohorts <- function() {
  cols <- c(neg = "#5687bd", pos = "#29936d", unknown = "#8b949e")[rownames(tab)]
  totals <- colSums(tab)
  mid <- barplot(tab, col = cols, beside = FALSE, border = NA,
                 main = "Dataset composition", ylab = "Number of transcripts",
                 ylim = c(0, max(1, totals) * 1.23),
                 legend.text = rownames(tab), args.legend = list(x = "topleft", bty = "n", cex = .8))
  bottom <- rep(0, ncol(tab))
  # Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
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
# Warunek: if (interactive(); wykonaj blok tylko po jego spelnieniu.
if (interactive()) plot_cohorts()
cat("\n===== PLIKI FASTA =====\n")
print(export_counts,row.names=FALSE)
cat("\n===== KONTROLA ZAKONCZONA =====\n")
cat("Raporty i wykres: ", normalizePath(out_dir), "\n")

# Raport czasu; preflight nie tworzy plikow.
codpod_tick("finalization")
write_tsv(codpod_times$rows,file.path(out_dir,"stage_timings.tsv"))
} # koniec warunku preflight_only
