# ==============================================================================
# CodPod | prepare_dataset_v4.1_functions.R
# Biblioteka funkcji pomocniczych V4.1 — bez wykonywania głównego pipeline'u.
# ==============================================================================
# Źródło: prepare_dataset_v4.1.R (lokalna wersja dostarczona w rozmowie).
# SHA256 źródła: 1d0450a3ff97d25726a10ae24293d1a726125b4c88187fb613b16461a75f979d
# Wszystkie 35 definicji funkcji i cztery słowniki biotypów zachowano bez zmian.
# Dodano wyłącznie dokumentację, inicjalizację pakietów i domyślny progress_enabled.
#
# UŻYCIE:
#   source("prepare_dataset_v4.1_functions.R", encoding="UTF-8")
#   # Następnie wklej kod z kalkulatora Ensembl lub Custom FASTA albo:
#   # source("prepare_dataset_v4.1_split_only.R", encoding="UTF-8")
#
# Wczytanie nie uruchamia testów, analizy, importu danych, losowania, eksportu,
# nie zmienia katalogu roboczego i nie tworzy katalogów wynikowych.
# Ładuje pakiety oraz definiuje funkcje i słowniki w środowisku source().
# Ponowne source() zastępuje definicje funkcji i słowników o tych samych nazwach.
# progress_enabled: zachowuje wcześniejszą wartość, jeśli już istnieje.
#
# INSTALACJA (jednorazowo, tylko gdy pakietów brakuje; nie wykonywana automatycznie):
#   if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
#   BiocManager::install(c("Biostrings", "GenomicRanges", "IRanges", "S4Vectors", "rtracklayer"))
# rtracklayer: import GTF w kodzie wykonawczym Ensembl, nie w samej bibliotece.
# Opcjonalnie: Rsamtools (indeksowany genom), txdbmaker i GenomicFeatures (TxDb),
# ggplot2 (wykresy w kodzie głównym). Nie są wymagane przy samym podziale FASTA.
#
# UWAGA: funkcje zachowują oryginalne domyślne argumenty V4.1, które mogą się
# różnić od ustawień głównego skryptu i kalkulatorów. Konfigurację podaj jawnie.
# Biblioteka nie zastępuje procedur importu, QC długości/wersji, klasyfikacji,
# przygotowania neutralnych tool_id ani pełnej legendy z generatorów HTML.
# ==============================================================================

# 00. ZALEŻNOŚCI I USTAWIENIA TECHNICZNE ----------------------------------------
local({
  required <- c("Biostrings", "GenomicRanges", "IRanges", "S4Vectors")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
  if(length(missing)) stop("Brak pakietów Bioconductor: ", paste(missing, collapse=", "),
                           ". Zainstaluj je przed source().", call.=FALSE)
})
suppressPackageStartupMessages({
  library(Biostrings)
  library(GenomicRanges)
})
if (!exists("progress_enabled", inherits=FALSE)) progress_enabled <- TRUE

# SŁOWNIKI BIOTYPÓW — operacyjna definicja klas V4.1 ----------------------------
# Nie uzywamy negacji protein_coding jako definicji non_coding.
pc_biotypes <- c("protein_coding", "IG_C_gene", "IG_D_gene", "IG_J_gene", "IG_V_gene",
                 "TR_C_gene", "TR_D_gene", "TR_J_gene", "TR_V_gene")
lncrna_biotypes <- c("lncRNA", "lincRNA", "antisense", "sense_intronic", "sense_overlapping",
                     "bidirectional_promoter_lncRNA", "3prime_overlapping_ncRNA", "macro_lncRNA",
                     "long_non_coding_RNA")
short_ncrna_biotypes <- c("miRNA", "snRNA", "snoRNA", "rRNA", "sRNA", "scaRNA", "scRNA",
                         "misc_RNA", "ribozyme", "vault_RNA", "Y_RNA", "Mt_rRNA", "Mt_tRNA", "tRNA")
all_ncrna_biotypes <- unique(c(lncrna_biotypes, short_ncrna_biotypes))

# ///////////////////////////////////////////////////////////////////////////////
# MALE FUNKCJE POMOCNICZE ---- (definicje przed kodem glownym 01-16)
# ///////////////////////////////////////////////////////////////////////////////

# 02: Pierwsze pole FASTA, a wersje usuwamy TYLKO z rozpoznanych ID Ensembl.

# =============================================================================
# FUNKCJA 01/35: extract_transcript_ids ----
# Moduł: Import i identyfikatory | V4.1, linia 238
# Cel / metoda: Normalizacja nie usuwa dowolnych sufiksów z kropką: MSTRG.123.1 pozostaje bez
#   zmian.
# Argumenty: x: nagłówki/ID, mode="exact": exact lub ensembl
# Zwraca: Wektor znakowy pierwszych tokenów, ewentualnie bez sufiksu wersji Ensembl. Nie
#   gwarantuje unikalności.
# Uwagi: Brak gwarancji unikalności; sprawdź anyDuplicated() po normalizacji.
# =============================================================================
extract_transcript_ids <- function(x, mode = "exact") {
  mode <- match.arg(mode, c("exact", "ensembl"))
  ids <- sub("[[:space:]].*$", "", trimws(as.character(x)))
  if (mode == "ensembl") ids <- sub("^(ENS[A-Z]*T[0-9]+)\\.[0-9]+$", "\\1", ids)
  ids
}

# Lokalny plik lub URL. Zalecamy lokalny cache i przypieta wersje Ensembl.

# =============================================================================
# FUNKCJA 02/35: read_fasta ----
# Moduł: Import FASTA | V4.1, linia 246
# Cel / metoda: Wczytuje DNAStringSet bez wykonywania klasyfikacji lub deduplikacji.
# Argumenty: file: pojedyncza ścieżka/URL lub NULL
# Zwraca: DNAStringSet; NULL daje pusty zestaw; stop przy nieistniejącym lokalnym pliku, pustym
#   FASTA/nagłówku/sekwencji.
# Uwagi: Jeden plik na wywołanie; zachowuje nagłówki. Wiele plików: read_reference_fastas().
# =============================================================================
read_fasta <- function(file) {
  if (is.null(file)) return(DNAStringSet())
  if (!grepl("^(https?|ftp)://", file) && !file.exists(file)) stop("Brak FASTA: ", file)
  s <- readDNAStringSet(file)
  if (!length(s) || is.null(names(s)) || any(!nzchar(names(s)))) stop("Pusty FASTA lub brak nazw: ", file)
  if (any(width(s) == 0L)) stop("Puste sekwencje: ", file)
  s
}

# V4.1 / 01-02: adapter wielu FASTA tylko dla input_mode="ensembl".
# read_fasta() pozostaje czytnikiem pojedynczego pliku, takze dla genomu.
# Zachowujemy kolejnosc plikow i rekordow; bez konwersji calych FASTA na tekst.
# Deduplikacja ID tutaj NIE jest deduplikacja biologiczna sekwencji z sekcji 12.
# Ten sam znormalizowany ID w dwoch plikach mozna scalic TYLKO gdy oryginalny
# ID (wlacznie z wersja) i cala sekwencja sa identyczne. Rozne naglowki opisowe
# sa dopuszczalne; zostaje pierwszy naglowek, a fasta_files zachowuje wszystkie
# sciezki pochodzenia (separator " | "). Konflikt lub duplikat w jednym pliku
# zatrzymuje analize. Rozne ID o tej samej sekwencji zachowujemy do sekcji 12.

# =============================================================================
# FUNKCJA 03/35: read_reference_fastas ----
# Moduł: Import wielu FASTA | V4.1, linia 264
# Cel / metoda: Scala tylko zgodne kopie tego samego ID i wersji; zachowuje ścieżki pochodzenia.
# Argumenty: files: niepusty wektor różnych ścieżek, mode="ensembl": normalizacja
# Zwraca: Lista seqs, fasta_files. Odrzuca powtórzone ID w pliku, konflikt wersji/sekwencji
#   między plikami; zgodne kopie scala. Kolejność wejścia zachowana.
# Uwagi: Nie usuwa różnych ID z identyczną sekwencją; od tego jest load_and_dedup().
# =============================================================================
read_reference_fastas <- function(files, mode="ensembl") {
  if (!is.character(files) || !length(files) || anyNA(files) ||
      any(!nzchar(files)) || anyDuplicated(files))
    stop("ref_fasta: podaj jedna lub kilka roznych, niepustych sciezek FASTA.")
  ss <- lapply(files,read_fasta)
  s <- if(length(ss)==1L) ss[[1L]] else do.call(c,unname(ss))
  origins <- rep(files,lengths(ss)); ids <- extract_transcript_ids(names(s),mode)
  if(anyNA(ids) || any(!nzchar(ids))) stop("Brak ID w referencyjnym FASTA.")
  for(j in seq_along(ss)) {
    if(anyDuplicated(extract_transcript_ids(names(ss[[j]]),mode)))
      stop("Nieunikalne ID po normalizacji wewnatrz FASTA: ",files[j])
  }
  repeated <- duplicated(ids) | duplicated(ids,fromLast=TRUE)
  if(any(repeated)) {
    groups <- split(which(repeated),ids[repeated])
    for(i in groups) {
      if(length(unique(extract_transcript_ids(names(s)[i],"exact")))!=1L)
        stop("Konflikt wersji ID pomiedzy FASTA: ",ids[i[1L]])
      if(length(unique(as.character(s[i])))!=1L)
        stop("Ten sam ID, rozne sekwencje pomiedzy FASTA: ",ids[i[1L]])
      origins[i[1L]] <- paste(unique(origins[i]),collapse=" | ")
    }
  }
  keep <- !duplicated(ids)
  message("REF FASTA: ",length(s)," rekordow, ",sum(keep)," unikalnych ID; scalono ",sum(!keep)," kopii.")
  list(seqs=s[keep],fasta_files=origins[keep])
}

# 03: Pobranie jednej kolumny GTF, bez bledu gdy atrybut nie wystepuje.

# =============================================================================
# FUNKCJA 04/35: gtf_field ----
# Moduł: Metadane GTF | V4.1, linia 293
# Cel / metoda: Bezpieczny dostęp do atrybutu metadanych GRanges, z NA dla braków.
# Argumenty: gr: GRanges, field: nazwa kolumny mcols
# Zwraca: Wektor character długości gr; brak kolumny/pusta wartość → NA.
# Uwagi: Nie interpretuje biologicznie zawartości kolumny.
# =============================================================================
gtf_field <- function(gr, field) {
  if (!field %in% names(S4Vectors::mcols(gr))) return(rep(NA_character_, length(gr)))
  x <- as.character(S4Vectors::mcols(gr)[[field]])
  x[!nzchar(x)] <- NA_character_
  x
}

# 03: Metadane transkryptu. Wiersze transcript maja pierwszenstwo, exony sa
# alternatywa dla StringTie i GTF bez jawnych rekordow transcript.
# Konflikty biotypow lub gene_id dla tego samego ID zatrzymuja analize.

# =============================================================================
# FUNKCJA 05/35: get_tx_meta ----
# Moduł: Metadane transkryptów | V4.1, linia 303
# Cel / metoda: Redukuje wiersze GTF do jednoznacznych par ID–wartość.
# Argumenty: gr: GTF GRanges, mode: ID
# Zwraca: Data.frame per ID z metadanymi; pick(x,field) redukuje unikalne pary
#   właściciel-wartość, konflikt zatrzymuje.
# Uwagi: GFF3 wymaga uprzedniego mapowania ID/Parent; konflikt atrybutów zatrzymuje funkcję.
# =============================================================================
get_tx_meta <- function(gr, mode) {
  types <- gtf_field(gr, "type")
  q <- gr[which(types %in% c("transcript", "mRNA", "exon"))]
  raw <- gtf_field(q, "transcript_id")
  ok <- !is.na(raw) & nzchar(raw)
  q <- q[ok]; raw <- raw[ok]
  if (!length(q)) stop("GTF nie ma transcript_id dla transcript/exon. GFF3 wymaga mapowania ID/Parent.")
  ids <- extract_transcript_ids(raw, mode)
  # V3: zamiast vapply() dla kazdego ID i kazdego pola, redukujemy cala
  # kolumne do unikalnych par ID-wartosc. Brak wartosci nie jest konfliktem.
  # Kolejnosc alfabetyczna ID jak w v2 (split); zachowujemy wszystkie metadane.
  keys <- sort(unique(ids)); owner <- match(ids, keys)
  pick <- function(x, field) {
    i <- which(!is.na(x) & nzchar(x))
    pairs <- unique(data.frame(owner=owner[i], value=x[i], stringsAsFactors=FALSE))
    dup <- anyDuplicated(pairs$owner)
    if (dup) stop("Konflikt ", field, " dla ", keys[pairs$owner[dup]])
    ans <- rep(NA_character_, length(keys))
    ans[pairs$owner] <- pairs$value
    ans
  }
  out <- data.frame(transcript_id=keys, gtf_transcript_id=pick(raw,"transcript_id"), stringsAsFactors=FALSE)
  for (f in c("gene_id","gene_name","gene_biotype","transcript_biotype","transcript_version")) {
    v <- gtf_field(q,f)
    if (f %in% c("gene_biotype","transcript_biotype")) {
      missing <- is.na(v)
      if (any(missing)) v[missing] <- gtf_field(q,sub("biotype$","type",f))[missing]
    }
    out[[f]] <- pick(v,f)
  }
  out
}

# 03: Eksony bezposrednio z GTF. Usuwamy tylko powtorzone zakresy tego samego
# transkryptu, nie eksony wspolne dla roznych izoform.

# =============================================================================
# FUNKCJA 06/35: get_exons_by_tx ----
# Moduł: Struktura transkryptów | V4.1, linia 338
# Cel / metoda: Sortuje i grupuje eksony w orientacji transkrypcji; usuwa duplikaty zakresów w
#   obrębie ID.
# Argumenty: gr: GTF, mode: ID, engine="gtf": gtf/txdb
# Zwraca: Nazwany GRangesList eksonów; jeden kontig/nić per ID, duplikaty zakresów usunięte,
#   5′→3′.
# Uwagi: Tryb txdb wymaga txdbmaker i GenomicFeatures; nie są konieczne do trybu gtf.
# =============================================================================
get_exons_by_tx <- function(gr, mode, engine = "gtf") {
  if (engine == "txdb") {
    txdb <- txdbmaker::makeTxDbFromGRanges(gr)
    ex <- GenomicFeatures::exonsBy(txdb, by="tx", use.names=TRUE)
    names(ex) <- extract_transcript_ids(names(ex),mode)
    if (anyNA(names(ex)) || anyDuplicated(names(ex))) stop("TxDb: nieunikalne ID")
    # Ta sama walidacja i kolejnosc co w adapterze GTF.
    keys <- names(ex); e <- unlist(ex,use.names=FALSE)
    owner <- rep(seq_along(ex),lengths(ex))
  } else {
    e <- gr[which(gtf_field(gr,"type")=="exon")]
    ids <- extract_transcript_ids(gtf_field(e,"transcript_id"),mode)
    ok <- !is.na(ids) & nzchar(ids)
    e <- e[ok]; ids <- ids[ok]
    if (!length(e)) stop("Brak eksonow z transcript_id w GTF.")
    keys <- sort(unique(ids)); owner <- match(ids,keys)
  }
  if (!length(e)) stop("Brak eksonow.")
  # V3: jedna operacja sortowania na plaskich wektorach, zadnego endoapply.
  # Ekson jest unikalny W TRANSKRYPCIE, nie w calym genomie.
  S4Vectors::mcols(e) <- NULL
  chr <- as.character(seqnames(e)); st <- as.character(strand(e))
  pairs <- unique(data.frame(owner=owner,chr=chr,st=st))
  if (anyDuplicated(pairs$owner)) stop("Transkrypt obejmuje rozne chromosomy lub nici.")
  keep <- !duplicated(data.frame(owner=owner,start=start(e),end=end(e)))
  e <- e[keep]; owner <- owner[keep]; st <- st[keep]
  # Uklad 5' -> 3' dla obu nici. Gwiazdka oznacza nieznana orientacje.
  o <- order(owner,ifelse(st=="-",-start(e),start(e)),end(e),method="radix")
  counts <- tabulate(owner,nbins=length(keys))
  if (any(counts==0L)) stop("Transkrypt bez eksonow w adapterze.")
  relist(e[o],IRanges::PartitioningByEnd(cumsum(counts),names=keys))
}

# V4.1 / 03A: pokrycie GTF przez FASTA wedlug biotypu transkryptu.
# Liczymy unikalne ID po normalizacji, nie geny i nie wiersze eksonow GTF.
# Unia ID: GTF-only, FASTA-only oraz matched; brak biotypu = osobna grupa.
# Pokrycie = matched / gtf_n. NA gdy brak rekordow GTF w danej grupie.
# Nie jest to jeszcze kontrola wersji, dlugosci, etykiet ani deduplikacji
# sekwencji: te pozostaja w 08, 09 i 12. Dla EX biotyp pozostaje opisowy.

# =============================================================================
# FUNKCJA 07/35: calc_fasta_coverage ----
# Moduł: Kontrola kompletności | V4.1, linia 377
# Cel / metoda: Rozdziela matched, gtf_only i fasta_only według biotypu.
# Argumenty: f: fasta_meta z transcript_id, m: tx_meta lub NULL, source: etykieta źródła
# Zwraca: Data.frame per biotyp, 3 rozłączne liczniki + sumy i coverage_percent; brak GTF → NA
#   procentu.
# Uwagi: Zgodność ID nie oznacza jeszcze zgodności wersji ani długości.
# =============================================================================
calc_fasta_coverage <- function(f, m, source) {
  gtf_ids <- if(is.null(m)) character() else m$transcript_id
  ids <- union(f$transcript_id,gtf_ids)
  has_fasta <- ids %in% f$transcript_id; has_gtf <- ids %in% gtf_ids
  b <- if(is.null(m)) rep(NA_character_,length(ids)) else m$transcript_biotype[match(ids,gtf_ids)]
  b[is.na(b) | !nzchar(b)] <- "(missing_biotype)"
  status <- ifelse(!has_gtf,"fasta_only",ifelse(!has_fasta,"gtf_only","matched"))
  t <- table(b,factor(status,levels=c("matched","gtf_only","fasta_only")))
  out <- data.frame(source=rep(source,nrow(t)),transcript_biotype=rownames(t),
    matched_n=as.integer(t[,"matched"]),gtf_only_n=as.integer(t[,"gtf_only"]),
    fasta_only_n=as.integer(t[,"fasta_only"]),stringsAsFactors=FALSE)
  out$gtf_n <- out$matched_n+out$gtf_only_n
  out$fasta_n <- out$matched_n+out$fasta_only_n
  out$coverage_percent <- ifelse(out$gtf_n>0,100*out$matched_n/out$gtf_n,NA_real_)
  out
}

# V4.1: wczesny warunek konieczny dla splitu w trybie ensembl. Nie zmieniamy
# extract_lnc ani slownikow, nie uzupelniamy klas na podstawie nazwy FASTA.
# Dodatnie liczebnosci nie gwarantuja poprawnego splitu po QC/deduplikacji.

# =============================================================================
# FUNKCJA 08/35: check_reference_classes ----
# Moduł: Kontrola klas | V4.1, linia 397
# Cel / metoda: Wykorzystuje cztery słowniki biotypów z tego pliku; warunek konieczny dla
#   podziału.
# Argumenty: coverage: raport REF, extract_lnc: ścieżka
# Zwraca: Niewidoczny wektor pc/nc/lnc, korzysta z globalnych słowników; stop gdy brak PC albo
#   wymaganej NC/lnc.
# Uwagi: Dodatnie liczebności nie gwarantują zachowania klas po deduplikacji i limitach.
# =============================================================================
check_reference_classes <- function(coverage,extract_lnc) {
  pc <- sum(coverage$matched_n[coverage$transcript_biotype %in% pc_biotypes])
  nc <- sum(coverage$matched_n[coverage$transcript_biotype %in% all_ncrna_biotypes])
  lnc <- sum(coverage$matched_n[coverage$transcript_biotype %in% lncrna_biotypes])
  cat("03A: REF FASTA+GTF | PC=",pc," | NC=",nc," | lncRNA=",lnc,"\n",sep="")
  if(pc==0L || (if(extract_lnc) lnc==0L else nc==0L))
    stop("Brak wymaganej klasy REF przed sekcja 04. Sprawdz ref_fasta i ref_gtf; klasyczny Ensembl wymaga zwykle cdna.all + ncrna. Nie zmieniaj extract_lnc tylko w celu ominiecia bledu.",call.=FALSE)
  invisible(c(pc=pc,nc=nc,lnc=lnc))
}

# 04: Najdluzszy kompletny ORF: ATG do PIERWSZEGO STOP w tej samej ramce.
# Wszystkie starty liczone osobno (ORF zagniezdzone tez); 3 ramki na nici cDNA.
# Standardowy kod jadrowy. Nie jest to dowod translacji; nie liczymy ORF bez STOP.

# =============================================================================
# FUNKCJA 09/35: calc_longest_orf_bp ----
# Moduł: Cechy sekwencyjne | V4.1, linia 410
# Cel / metoda: Wektorowe wyszukiwanie ATG i pierwszego STOP w tej samej ramce, na nici cDNA.
# Argumenty: dna_set: DNAStringSet, min_nt=6L: próg długości kompletnego ORF
# Zwraca: 4 kolumny (max_orf_len, orf_count, orf_start, orf_end); bez transcript_id; 3 ramki i
#   pierwszy STOP.
# Uwagi: Długość ORF w nt, wraz ze STOP; standardowy kod jądrowy, nie dowód translacji.
# =============================================================================
calc_longest_orf_bp <- function(dna_set, min_nt = 6L) {
  n <- length(dna_set)
  out <- data.frame(max_orf_len=integer(n),orf_count=integer(n),
                    orf_start=rep(NA_integer_,n),orf_end=rep(NA_integer_,n))
  if (!n) return(out)
  # Dopasowania wzorcow wykonuje Biostrings. Wektor pozycji + wlasciciel
  # pozwalaja uniknac petli po kazdym transkrypcie i kazdej ramce odczytu.
  hits <- function(pattern) {
    x <- start(vmatchPattern(pattern,dna_set))
    list(pos=unlist(x,use.names=FALSE),owner=rep(seq_len(n),lengths(x)))
  }
  a <- hits("ATG"); if (!length(a$pos)) return(out)
  b <- lapply(c("TAA","TAG","TGA"),hits)
  sp <- unlist(lapply(b,`[[`,"pos"),use.names=FALSE)
  so <- unlist(lapply(b,`[[`,"owner"),use.names=FALSE)
  if (!length(sp)) return(out)
  # Kodujemy (transkrypt, ramka, pozycja) w rozlacznych przedzialach liczbowych.
  # Double zapobiega przepelnieniu 32-bit; w typowej porcji klucze sa dokladne.
  stride <- as.double(width(dna_set))+1
  offset <- c(0,cumsum(3*stride))[seq_len(n)]
  if (sum(3*stride)>=2^53) stop("Za duza porcja dla kluczy ORF.")
  ak <- offset[a$owner]+(a$pos%%3L)*stride[a$owner]+a$pos
  bk <- offset[so]+(sp%%3L)*stride[so]+sp
  o <- order(bk,method="radix"); bk <- bk[o]; sp <- sp[o]; so <- so[o]
  # findInterval + 1 = pierwszy STOP scisle za START; sprawdzamy wlasciciela
  # i ramke, zeby nie przejsc przypadkiem do nastepnej ramki/transkryptu.
  j <- findInterval(ak,bk)+1L
  i <- which(j<=length(bk)); j <- j[i]
  good <- so[j]==a$owner[i] & sp[j]%%3L==a$pos[i]%%3L
  i <- i[good]; j <- j[good]
  len <- sp[j]-a$pos[i]+3L
  good <- len>=min_nt; i <- i[good]; len <- len[good]
  if (!length(i)) return(out)
  owner <- a$owner[i]; beg <- a$pos[i]
  out$orf_count <- tabulate(owner,nbins=n)
  # Remis dlugosci: najwczesniejszy START, identycznie jak w v2.
  o <- order(owner,-len,beg,method="radix"); best <- o[!duplicated(owner[o])]
  k <- owner[best]
  out$max_orf_len[k] <- len[best]; out$orf_start[k] <- beg[best]
  out$orf_end[k] <- beg[best]+len[best]-1L
  out
}

# 04: Cechy FASTA obliczane niezaleznie od etykiety. Sklad jako ulamek 0-1.
# GC = (G+C)/(A+C+G+T); niejednoznaczne symbole raportujemy osobno.

# =============================================================================
# FUNKCJA 10/35: calc_sequence_features ----
# Moduł: Cechy sekwencyjne | V4.1, linia 455
# Cel / metoda: Skład ACGT, entropia, ORF, dwa motywy PAS, terminalny A-run, k-mery.
# Argumenty: s: DNAStringSet, ids: równoległy wektor, pas_window=100L, min_orf_nt=6L,
#   kmers=FALSE (dodaj trimery)
# Zwraca: Data.frame per sekwencja w tej samej kolejności; skład, ORF, PAS, A-run, k2 i
#   opcjonalnie k3.
# Uwagi: GC i skład względem ACGT; frakcje N/ambiguous względem długości. PAS nie dowodzi
#   poliadenylacji.
# =============================================================================
calc_sequence_features <- function(s, ids, pas_window=100L, min_orf_nt=6L, kmers=FALSE) {
  stopifnot(length(s)==length(ids),all(width(s)>0))
  n <- width(s); acgt <- letterFrequency(s,letters=c("A","C","G","T","N"))
  denom <- rowSums(acgt[,1:4,drop=FALSE]); p <- acgt[,1:4,drop=FALSE]/ifelse(denom==0,NA_real_,denom)
  ent <- -rowSums(ifelse(p>0,p*log2(p),0)); ent[denom==0] <- NA_real_
  out <- data.frame(transcript_id=ids,seq_length=n,gc_content=p[,"G"]+p[,"C"],
    a_content=p[,"A"],c_content=p[,"C"],g_content=p[,"G"],t_content=p[,"T"],
    n_fraction=acgt[,"N"]/n,ambiguous_fraction=1-denom/n,sequence_entropy=ent)
  out <- cbind(out,calc_longest_orf_bp(s,min_orf_nt)); out$orf_coverage <- out$max_orf_len/n
  # PAS: wyszukiwanie obu motywow w Biostrings, rowniez nakladajacych sie.
  tail_seq <- subseq(s,start=pmax(1L,n-pas_window+1L)); tail_n <- width(tail_seq)
  last_hit <- function(pattern) {
    x <- start(vmatchPattern(pattern,tail_seq)); counts <- lengths(x)
    ans <- rep(-Inf,length(s)); i <- which(counts>0L)
    ans[i] <- unlist(x,use.names=FALSE)[cumsum(counts)[i]]
    ans
  }
  last <- pmax(last_hit("AATAAA"),last_hit("ATTAAA"))
  out$pas_present <- is.finite(last)
  out$pas_distance_from_end <- ifelse(out$pas_present,tail_n-last-5L,NA_real_)
  # Odwracamy sekwencje bez komplementowania; kotwica ^A+ nie skanuje
  # calego tekstu w poszukiwaniu wewnetrznych ciagow A. Nie jest to dowod poly(A).
  tail_a <- regexpr("^A+",as.character(reverse(s)),perl=TRUE)
  out$terminal_A_run <- pmax(0L,attr(tail_a,"match.length"))
  for (k in if(kmers)c(2L,3L) else 2L) {
    freq <- oligonucleotideFrequency(s,width=k,as.prob=FALSE)
    den <- rowSums(freq); freq <- freq/ifelse(den==0,NA_real_,den)
    colnames(freq) <- paste0("k",k,"_",colnames(freq))
    out <- cbind(out,as.data.frame(freq))
  }
  out
}

# 05: Statystyki eksonow i intronow z rzeczywistych zakresow.
# Brak intronow: liczba i suma = 0, srednia/min/max/SD/ratio = NA (nie dotyczy).
# Nakladajace sie eksony w jednym transkrypcie sa bledem struktury, nie sumujemy
# ich po cichu. Nieznana nic: nie interpretujemy pierwszego/ostatniego eksonu.
# V3: sumy, mediany, min/max i SD bez osobnych obiektow GRanges dla kazdego ID.
# Sortujemy wartosci w grupach; mediana = srodkowe indeksy w plaskim wektorze.
# Dla pustych grup suma=0, reszta NA. SD probkowe, tak jak stats::sd().

# =============================================================================
# FUNKCJA 11/35: grouped_width_stats ----
# Moduł: Wektoryzacja statystyk | V4.1, linia 495
# Cel / metoda: Agregacja płaskiego wektora długości według właściciela, bez pętli po
#   transkryptach.
# Argumenty: w: długości, owner: integer 1..n dla każdej, n: liczba grup
# Zwraca: Lista count/total/mean/median/min/max/sd, pozycje odpowiadają grupom 1..n; uwzględnia
#   puste.
# Uwagi: Puste grupy: count/total 0, inne statystyki NA; SD próbkowe.
# =============================================================================
grouped_width_stats <- function(w, owner, n) {
  counts <- tabulate(owner,nbins=n); active <- which(counts>0L)
  total <- numeric(n); squares <- numeric(n)
  if (length(w)) {
    sums <- rowsum(cbind(w=as.double(w),sq=as.double(w)^2),owner,reorder=TRUE)
    idx <- as.integer(rownames(sums)); total[idx] <- sums[,1]; squares[idx] <- sums[,2]
  }
  o <- order(owner,w,method="radix"); sorted <- w[o]
  hi <- cumsum(counts); lo <- hi-counts+1L
  mn <- mx <- med <- avg <- dev <- rep(NA_real_,n)
  mn[active] <- sorted[lo[active]]; mx[active] <- sorted[hi[active]]
  med[active] <- (as.double(sorted[floor((lo[active]+hi[active])/2)])+
                  as.double(sorted[ceiling((lo[active]+hi[active])/2)]))/2
  avg[active] <- total[active]/counts[active]
  j <- which(counts>1L)
  dev[j] <- sqrt(pmax(0,(squares[j]-total[j]^2/counts[j])/(counts[j]-1L)))
  list(count=counts,total=total,mean=avg,median=med,min=mn,max=mx,sd=dev)
}

# Wspolny plaski uklad rosnaco po wspolrzednych genomowych.
# Uwaga: pierwszego eksonu biologicznego nie mylimy z lewym na nici minus.

# =============================================================================
# FUNKCJA 12/35: flat_exons ----
# Moduł: Wektoryzacja zakresów | V4.1, linia 516
# Cel / metoda: Spłaszcza i sortuje zakresy genomowo oraz mapuje je na właścicieli.
# Argumenty: ex: nazwany GRangesList niepustych grup eksonów transkryptów
# Zwraca: Lista z (z: spłaszczony GRanges, owner, n: liczba eksonów per tx, lo/hi: skrajne
#   indeksy, pairs: indeksy lewego eksonu każdej pary); stop przy nakładaniu/przyleganiu.
# Uwagi: Oczekuje niepustych grup eksonów; przerwy <= 0 są błędem.
# =============================================================================
flat_exons <- function(ex) {
  n <- lengths(ex); z <- unlist(ex,use.names=FALSE)
  owner <- rep(seq_along(ex),n)
  o <- order(owner,start(z),end(z),method="radix")
  z <- z[o]; owner <- owner[o]
  hi <- cumsum(n); lo <- hi-n+1L
  i <- seq_len(max(0L,length(z)-1L)); i <- i[owner[i]==owner[i+1L]]
  if (any(start(z)[i+1L]-end(z)[i]-1L<=0L)) stop("Nakladajace lub przylegajace eksony w transkrypcie.")
  list(z=z,owner=owner,n=n,lo=lo,hi=hi,pairs=i)
}


# =============================================================================
# FUNKCJA 13/35: calc_exon_features ----
# Moduł: Architektura ekson–intron | V4.1, linia 527
# Cel / metoda: Agreguje długości i liczebności eksonów/intronów oraz uwzględnia orientację
#   nici.
# Argumenty: ex: GRangesList, introns=NULL: opcjonalnie gotowy zgodny GRangesList
# Zwraca: Data.frame per ID z licznikami, sumami, statystykami długości, span, density,
#   first/last; gdy introns podane kontroluje nazwy i liczebności.
# Uwagi: Monoeksonowe: brak intronów to 0; statystyki długości i ratio intronów mogą być NA.
# =============================================================================
calc_exon_features <- function(ex, introns=NULL) {
  # Jezeli introny zostaly juz wyznaczone w 03, nie wyznaczamy ich drugi raz.
  f <- flat_exons(ex); z <- f$z; w <- width(z); n <- length(ex)
  a <- grouped_width_stats(w,f$owner,n)
  if (is.null(introns)) {
    i <- f$pairs; gaps <- start(z)[i+1L]-end(z)[i]-1L
    b <- grouped_width_stats(gaps,f$owner[i],n)
  } else {
    stopifnot(identical(names(ex),names(introns)),all(lengths(introns)==pmax(f$n-1L,0L)))
    b <- grouped_width_stats(width(unlist(introns,use.names=FALSE)),rep(seq_len(n),lengths(introns)),n)
  }
  st <- as.character(strand(z))[f$lo]
  first <- ifelse(st=="-",w[f$hi],w[f$lo]); last <- ifelse(st=="-",w[f$lo],w[f$hi])
  first[st=="*"] <- NA; last[st=="*"] <- NA
  span <- end(z)[f$hi]-start(z)[f$lo]+1L
  data.frame(transcript_id=names(ex),exon_count=a$count,tx_length=a$total,
    mean_exon_len=a$mean,median_exon_len=a$median,min_exon_len=a$min,max_exon_len=a$max,sd_exon_len=a$sd,
    first_exon_len=first,last_exon_len=last,genomic_span=span,exon_density=a$total/span,
    first_exon_fraction=first/a$total,last_exon_fraction=last/a$total,
    intron_count=b$count,total_intron_len=b$total,mean_intron_len=b$mean,median_intron_len=b$median,
    min_intron_len=b$min,max_intron_len=b$max,sd_intron_len=b$sd,
    exon_intron_ratio=ifelse(b$total>0,a$total/b$total,NA_real_),row.names=NULL)
}

# 05: Intron jako przerwa miedzy kolejnymi eksonami tej samej izoformy.

# =============================================================================
# FUNKCJA 14/35: get_introns_by_tx ----
# Moduł: Wyznaczanie intronów | V4.1, linia 552
# Cel / metoda: Przerwa pomiędzy kolejnymi eksonami tej samej izoformy.
# Argumenty: ex: eksony
# Zwraca: GRangesList przerw w kolejności genomowej, również puste grupy.
# Uwagi: Współrzędne 1-based inclusive; porządek genomowy, nie biologiczny dla nici minus.
# =============================================================================
get_introns_by_tx <- function(ex) {
  f <- flat_exons(ex); z <- f$z; i <- f$pairs
  a <- end(z)[i]+1L; b <- start(z)[i+1L]-1L
  # Jeden GRanges, potem relist; jednoeksonowe transkrypty = puste grupy.
  intr <- GRanges(seqnames=seqnames(z)[i],IRanges::IRanges(a,b),strand=strand(z)[i],seqinfo=seqinfo(z))
  relist(intr,IRanges::PartitioningByEnd(cumsum(pmax(f$n-1L,0L)),names=names(ex)))
}

# 05: Zakresy transkryptow od pierwszej do ostatniej pozycji genomowej.

# =============================================================================
# FUNKCJA 15/35: get_tx_ranges ----
# Moduł: Zakresy transkryptów | V4.1, linia 561
# Cel / metoda: Zakres od skrajnego początku do skrajnego końca eksonów.
# Argumenty: ex: eksony
# Zwraca: Nazwany GRanges po jednym zakresie per ID; stop przy braku eksonów.
# Uwagi: Obejmuje introny, więc szerokość zakresu nie jest długością cDNA.
# =============================================================================
get_tx_ranges <- function(ex) {
  f <- flat_exons(ex); z <- f$z
  if (any(f$n==0L)) stop("Transkrypt bez eksonow.")
  ans <- GRanges(seqnames(z)[f$lo],IRanges::IRanges(start(z)[f$lo],end(z)[f$hi]),
                 strand=strand(z)[f$lo],seqinfo=seqinfo(z))
  names(ans) <- names(ex); ans
}

# 06: Słownik referencyjnych loci PC. W pierwszej kolejnosci gene_biotype;
# gdy brak gene_biotype, jedynie jawny coding transcript jako zrodlo genu PC.
# Do zakresu genu wlaczamy wszystkie jego znane izoformy. TSS odnosimy do
# startow poszczegolnych transkryptow tych genow, a nie jednego startu genu.

# =============================================================================
# FUNKCJA 16/35: build_pc_reference ----
# Moduł: Referencja genomowa PC | V4.1, linia 573
# Cel / metoda: Buduje loci genów PC wraz z zakresami izoform, unią eksonów i intronów.
# Argumenty: meta: tx_meta, ex: GRangesList eksonów, tx: zakresy, introns: GRangesList
# Zwraca: Lista genes/tx/exons/introns/contigs albo NULL; globalne pc_biotypes. Zakresy
#   wszystkich izoform genów PC.
# Uwagi: Opiera się na pc_biotypes; gene_biotype ma pierwszeństwo, brak może być uzupełniony
#   biotypem transkryptu.
# =============================================================================
build_pc_reference <- function(meta, ex, tx, introns) {
  m <- meta[match(names(tx), meta$transcript_id), , drop=FALSE]
  gene <- m$gene_id
  pc <- !is.na(gene) & (m$gene_biotype %in% pc_biotypes |
                       (is.na(m$gene_biotype) & m$transcript_biotype %in% pc_biotypes))
  pc_genes <- unique(gene[pc]); idx <- which(gene %in% pc_genes)
  if (!length(idx)) return(NULL)
  # Zakres genu: min start i max end wszystkich izoform, bez petli po genach.
  z <- tx[idx]; keys <- sort(unique(gene[idx])); own <- match(gene[idx],keys)
  pairs <- unique(data.frame(own=own,chr=as.character(seqnames(z)),st=as.character(strand(z))))
  if (anyDuplicated(pairs$own)) stop("Gen PC na wielu kontigach/ niciach; sprawdz adnotacje.")
  lo <- order(own,start(z),method="radix"); lo <- lo[!duplicated(own[lo])]
  hi <- order(own,-end(z),method="radix"); hi <- hi[!duplicated(own[hi])]
  gene_ranges <- GRanges(seqnames(z)[lo],IRanges::IRanges(start(z)[lo],end(z)[hi]),strand=strand(z)[lo],seqinfo=seqinfo(z))
  names(gene_ranges) <- keys
  e <- ex[names(tx)[idx]]; intr <- introns[names(tx)[idx]]
  # Unia eksonow per nic redukuje liczbe redundantnych trafien izoform.
  list(genes=gene_ranges, tx=tx[idx], exons=reduce(unlist(e,use.names=FALSE),ignore.strand=FALSE),
       introns=unique(unlist(intr,use.names=FALSE)),
       contigs=unique(as.character(seqnames(tx))))
}

# 06: Obliczanie kontekstu genomowego. UWAGA: opisowe, nie Core ML.
# Dystans do zakresu genu = liczba baz pomiedzy zakresami; 0 takze dla sasiednich.
# Nakladanie sprawdzamy findOverlaps, nigdy przez sam warunek distance==0.
# Flagi obu nici moga byc jednoczesnie TRUE. Nieznana nic = NA dla orientacji.

# =============================================================================
# FUNKCJA 17/35: calc_genomic_features ----
# Moduł: Kontekst genomowy | V4.1, linia 599
# Cel / metoda: Wyznacza nakładanie, odległości do PC/TSS, orientację i klasy lokalizacji.
# Argumenty: tx: query ranges, ex: query eksony, meta: query meta, pc_ref: referencja lub NULL,
#   source="reference"
# Zwraca: Data.frame kontekstu per query ID; source reference aktywuje kategorię własnego locus
#   PC.
# Uwagi: Cechy opisowe, potencjalny leakage etykiet; wymagają zgodnego assembly i nazw kontigów.
# =============================================================================
calc_genomic_features <- function(tx, ex, meta, pc_ref, source="reference") {
  n <- length(tx); ids <- names(tx)
  out <- data.frame(transcript_id=ids, dist_to_pc=rep(NA_real_,n), nearest_pc_gene_id=rep(NA_character_,n),
    dist_to_nearest_tss=rep(NA_real_,n), genomic_class=rep(NA_character_,n), neighbor_orientation=rep(NA_character_,n),
    overlap_same_strand=rep(NA,n), overlap_opposite_strand=rep(NA,n), overlap_pc=rep(NA,n),
    exonic_overlap_bp=rep(NA_real_,n), exonic_overlap_fraction=rep(NA_real_,n), overlapping_pc_genes=rep(NA_integer_,n))
  if (is.null(pc_ref)) return(out)
  pc <- pc_ref$genes
  covered <- as.character(seqnames(tx)) %in% pc_ref$contigs
  known <- as.character(strand(tx)) %in% c("+","-")
  idx <- which(covered); if (!length(idx)) return(out)
  # Niezalezne flagi i liczba trafionych genow, bez wnioskowania z odleglosci.
  h <- findOverlaps(tx, pc, ignore.strand=TRUE)
  q <- S4Vectors::queryHits(h); s <- S4Vectors::subjectHits(h)
  qs <- as.character(strand(tx))[q]; ss <- as.character(strand(pc))[s]
  good <- qs %in% c("+","-") & ss %in% c("+","-")
  out$overlap_pc[idx] <- FALSE; out$overlap_pc[unique(q)] <- TRUE
  out$overlapping_pc_genes[idx] <- tabulate(q, n)[idx]
  out$overlap_same_strand[covered & known] <- FALSE
  out$overlap_opposite_strand[covered & known] <- FALSE
  out$overlap_same_strand[unique(q[good & qs==ss])] <- TRUE
  out$overlap_opposite_strand[unique(q[good & qs!=ss])] <- TRUE
  # Nieznana nic genu PC nie jest dowodem zgodnosci/ przeciwnosci nici.
  uncertain <- unique(q[!good]); out$overlap_same_strand[uncertain] <- NA
  out$overlap_opposite_strand[uncertain] <- NA
  near <- distanceToNearest(tx, pc, ignore.strand=TRUE)
  nq <- S4Vectors::queryHits(near); ns <- S4Vectors::subjectHits(near)
  out$dist_to_pc[nq] <- S4Vectors::mcols(near)$distance
  out$nearest_pc_gene_id[nq] <- names(pc)[ns]
  # TSS jako pojedyncza pozycja 5'; dystans = roznica wspolrzednych (nie gap).
  qt <- which(known); rt <- which(as.character(strand(pc_ref$tx)) %in% c("+","-"))
  if(length(qt) && length(rt)) {
    a <- promoters(tx[qt], upstream=0, downstream=1)
    b <- promoters(pc_ref$tx[rt], upstream=0, downstream=1)
    # distanceToNearest ma remis 0 przy overlap i sasiedztwie; dla TSS
    # obliczamy dokladna odleglosc punktow na kazdym chromosomie.
    ac <- as.character(seqnames(a)); bc <- as.character(seqnames(b))
    for(chr in intersect(unique(ac),unique(bc))) {
      i <- which(ac==chr); av <- start(a)[i]; bv <- sort(unique(start(b)[bc==chr]))
      j <- findInterval(av,bv)
      left <- ifelse(j>0L,abs(av-bv[pmax(j,1L)]),Inf)
      right <- ifelse(j<length(bv),abs(av-bv[pmin(j+1L,length(bv))]),Inf)
      out$dist_to_nearest_tss[qt[i]] <- pmin(left,right)
    }
  }
  # Orientacja wzgledem najblizszego genu; dla nakladajacych sie pozostaw opis overlap.
  a <- as.character(strand(tx))[nq]; b <- as.character(strand(pc))[ns]
  ok <- a %in% c("+","-") & b %in% c("+","-") & !out$overlap_pc[nq]
  ori <- ifelse(a==b,"tandem", ifelse((start(tx)[nq]<start(pc)[ns] & a=="-") |
       (start(tx)[nq]>start(pc)[ns] & a=="+"),"divergent","convergent"))
  out$neighbor_orientation[nq[ok]] <- ori[ok]
  # Rzeczywiste eksony query vs eksony PC. Sumujemy UNIE przecięc, nie trafienia.
  qe <- unlist(ex[ids], use.names=FALSE); owner <- rep(seq_len(n), lengths(ex[ids]))
  eh <- findOverlaps(qe, pc_ref$exons, ignore.strand=TRUE)
  eq <- S4Vectors::queryHits(eh); es <- S4Vectors::subjectHits(eh)
  out$exonic_overlap_bp[idx] <- 0
  same_ex <- integer()
  if(length(eq)) {
    a <- as.character(strand(qe))[eq]; b <- as.character(strand(pc_ref$exons))[es]
    same_ex <- unique(owner[eq[a==b & a %in% c("+","-")]])
  }
  # Do liczby bp stosujemy UNIE eksonow PC obu nici. Dzieki temu kazda
  # baza jest liczona tylko raz, nawet przy nakladaniu genow na obu niciach.
  # Eksony query sa rozlaczne w obrebie transkryptu (kontrola w 03).
  pc_union <- reduce(pc_ref$exons,ignore.strand=TRUE)
  uh <- findOverlaps(qe,pc_union,ignore.strand=TRUE)
  uq <- S4Vectors::queryHits(uh); us <- S4Vectors::subjectHits(uh)
  if(length(uq)) {
    bp <- pmin(end(qe)[uq],end(pc_union)[us])-pmax(start(qe)[uq],start(pc_union)[us])+1L
    sums <- rowsum(matrix(as.double(bp),ncol=1L),owner[uq],reorder=FALSE)
    out$exonic_overlap_bp[as.integer(rownames(sums))] <- sums[,1]
  }
  txlen <- as.numeric(sum(width(ex[ids])))
  out$exonic_overlap_fraction <- out$exonic_overlap_bp/txlen
  # Sense intronic: CALY zakres query miesci sie w konkretnym intronie PC.
  ih <- findOverlaps(tx,pc_ref$introns,type="within",ignore.strand=FALSE)
  intronic <- unique(S4Vectors::queryHits(ih))
  out$genomic_class[covered & !out$overlap_pc] <- "intergenic"
  out$genomic_class[covered & out$overlap_pc] <- "overlap_unresolved"
  opp <- which(out$overlap_opposite_strand %in% TRUE)
  out$genomic_class[opp] <- "antisense"
  same <- which(out$overlap_same_strand %in% TRUE)
  out$genomic_class[same] <- "sense_other_overlap"
  out$genomic_class[intersect(same,intronic)] <- "sense_intronic"
  out$genomic_class[intersect(same,same_ex)] <- "sense_overlapping"
  both <- intersect(same,opp); out$genomic_class[both] <- "mixed_strand_overlap"
  # Wlasny gen PC jest jawna informacja z adnotacji; NIGDY nie podajemy tej
  # kolumny do Core ML. Dla EX identyfikatory genow StringTie nie sa rownowazne.
  if(source=="reference") {
    g <- meta$gene_id[match(ids,meta$transcript_id)]
    out$genomic_class[which(g %in% names(pc))] <- "protein_coding_locus"
  }
  out
}

# 07: OPCJONALNA ANALIZA MOTYWOW SPLICINGOWYCH -------------------------------
# Wspolne definicje biologiczne V3/V4; rozni sie wylacznie dostep do DNA.
# Wspolrzedne GTF/GRanges sa 1-based inclusive. Intron to przerwa miedzy
# eksonami; pobieramy 2 nt na lewym i prawym koncu INTRONU (nie eksonu).
# Dla nici +: donor=lewy koniec, akceptor=prawy koniec.
# Dla nici -: donor=reverseComplement(prawy), akceptor=RC(lewy).
# GT-AG, GC-AG, AT-AC raportujemy oddzielnie; ich suma to operacyjna
# definicja canonical_junctions w projekcie. Nie przypisujemy typu spliceosomu.
# Inne pary A/C/G/T = noncanonical. Brak kontigu, pozycja poza genomem,
# nieznana nic, intron <4 nt lub zasady niejednoznaczne = unknown.
# To cechy sekwencji genomowej, nie dowod eksperymentalnego splicingu.
# Liczymy wystapienia intronow w transkryptach (wspolny intron izoform
# liczy sie wielokrotnie). Unikalne junctions i dalsze cechy to kolejny etap.

# Biostrings: jeden import bez indeksow. Zachowujemy tylko pierwsze pole
# naglowka, np. "7 dna:chromosome chromosome:GRCm39:7:..." -> "7".
# Nie konwertujemy calego genomu na character: to znacznie zwiekszyloby RAM.

# =============================================================================
# FUNKCJA 18/35: read_genome_biostrings ----
# Moduł: Import DNA genomowego | V4.1, linia 711
# Cel / metoda: Wczytuje genom do RAM, skracając nagłówki do pierwszego tokenu.
# Argumenty: genome_file: FASTA genomu
# Zwraca: DNAStringSet nazwany pierwszym tokenem nagłówka; stop przy powtórzonych/pustych
#   nazwach.
# Uwagi: Nie wymaga FAI; zużycie RAM zależy od genomu. Nie zmienia nazw chr1/1.
# =============================================================================
read_genome_biostrings <- function(genome_file) {
  g <- read_fasta(genome_file)
  names(g) <- extract_transcript_ids(names(g),"exact")
  if(anyNA(names(g)) || any(!nzchar(names(g))) || anyDuplicated(names(g)))
    stop("Genom: brak lub powtorzone nazwy kontigow po obcieciu naglowkow.")
  g
}

# Wspolny szablon zachowuje wszystkie kolumny rowniez przy engine="none".
# NA = nie wykonano analizy; 0 = wykonano i stwierdzono brak zdarzen.

# =============================================================================
# FUNKCJA 19/35: empty_splice_features ----
# Moduł: Brak analizy splicingu | V4.1, linia 721
# Cel / metoda: Tworzy szablon zachowujący schemat kolumn przy wyłączonej analizie.
# Argumenty: introns: nazwany GRangesList
# Zwraca: Data.frame transcript_id + 7 kolumn NA odpowiednich typów; używane przez none.
# Uwagi: NA oznacza brak pomiaru, a nie brak intronów niekanonicznych.
# =============================================================================
empty_splice_features <- function(introns) {
  n <- length(introns)
  data.frame(transcript_id=as.character(names(introns)),
    gt_ag=rep(NA_integer_,n),gc_ag=rep(NA_integer_,n),at_ac=rep(NA_integer_,n),
    canonical_junctions=rep(NA_integer_,n),noncanonical_junctions=rep(NA_integer_,n),
    unknown_junctions=rep(NA_integer_,n),noncanonical_fraction=rep(NA_real_,n))
}

# Wspolny etap interpretacji: oba silniki dostarczaja fragmenty w orientacji
# genomowej (+). Funkcja NIE otrzymuje etykiet PC/NC ani informacji o EX.
# Konwertujemy do DNAStringSet tylko krotkie fragmenty na nici minus.

# =============================================================================
# FUNKCJA 20/35: classify_splice_motifs ----
# Moduł: Interpretacja donor–akceptor | V4.1, linia 732
# Cel / metoda: Dla nici minus zamienia końce i stosuje reverseComplement.
# Argumenty: left, right: równoległe fragmenty 2 nt w orientacji genomowej; st: + lub -
# Zwraca: Wektor XX-YY w orientacji transkrypcji albo unknown; dla minus RC i zamiana końców.
# Uwagi: Nieznana nić lub nie-ACGT daje unknown; nie rozpoznaje typu spliceosomu.
# =============================================================================
classify_splice_motifs <- function(left,right,st) {
  stopifnot(length(left)==length(right),length(left)==length(st),
            all(st %in% c("+","-")))
  d <- as.character(left); ac <- as.character(right)
  minus <- st=="-"
  if(any(minus)) {
    d[minus] <- as.character(reverseComplement(DNAStringSet(right[minus])))
    ac[minus] <- as.character(reverseComplement(DNAStringSet(left[minus])))
  }
  good <- grepl("^[ACGT]{2}$",d) & grepl("^[ACGT]{2}$",ac)
  ans <- rep("unknown",length(st))
  ans[good] <- paste(d[good],ac[good],sep="-")
  ans
}

# Dla obu silnikow zachowujemy wspolne zasady poprawnosci zakresow oraz
# tabulacje per transkrypt. Nie przelaczamy automatycznie silnika po bledzie.
# Argument genome pozwala przekazac juz wczytany DNAStringSet (REF i EX
# korzystaja z jednego obiektu). Bez niego funkcja moze wykonac osobny import.

# =============================================================================
# FUNKCJA 21/35: calc_splice_features ----
# Moduł: Wektorowa analiza splicingu | V4.1, linia 751
# Cel / metoda: Biostrings: Views po kontigach i porcjach; Rsamtools: indeksowane odczyty; none:
#   NA.
# Argumenty: introns, genome_file=NULL, engine="biostrings", genome=NULL (gotowy DNAStringSet),
#   chunk_size=100000L
# Zwraca: Tabela zliczeń i fraction; obsługuje trzy silniki; przy gotowym genome nie czyta
#   ponownie w Biostrings; nie modyfikuje genomu.
# Uwagi: GT-AG, GC-AG, AT-AC stanowią operacyjną grupę canonical; liczy wystąpienia, nie
#   unikalne introny. progress_enabled steruje komunikatami.
# =============================================================================
calc_splice_features <- function(introns, genome_file=NULL, engine="biostrings",
                                 genome=NULL, chunk_size=100000L) {
  engine <- match.arg(engine,c("biostrings","rsamtools","none"))
  stopifnot(length(chunk_size)==1L,is.finite(chunk_size),chunk_size>=1,
            chunk_size==floor(chunk_size),chunk_size<=.Machine$integer.max)
  n <- length(introns); counts <- lengths(introns)
  out <- empty_splice_features(introns)
  # NULL bez obiektu genomu zachowuje sie jak w V3 (brak analizy).
  if(engine=="none" || (is.null(genome_file) && is.null(genome))) return(out)
  if(engine=="biostrings") {
    if(is.null(genome)) genome <- read_genome_biostrings(genome_file)
    stopifnot(is(genome,"DNAStringSet"),length(genome)>0L,
              !is.null(names(genome)),!anyNA(names(genome)),
              all(nzchar(names(genome))),!anyDuplicated(names(genome)))
    lens <- setNames(width(genome),names(genome))
  } else {
    if(is.null(genome_file) || !file.exists(genome_file)) stop("Brak genomu dla rsamtools: ",genome_file)
    fai <- paste0(genome_file,".fai"); gzi <- paste0(genome_file,".gzi")
    if(!file.exists(fai)) stop("Brak FAI: ",fai)
    # Rozpoznajemy gzip po sygnaturze, nie rozszerzeniu. Sam zwykly gzip
    # nie jest BGZF; plik i indeksy musza byc przygotowane poza tym skryptem.
    gz <- identical(readBin(genome_file,what="raw",n=2L),as.raw(c(31,139)))
    if(gz && !file.exists(gzi)) stop("Kompresja: wymagany BGZF z GZI i FAI; zwykly gzip -> biostrings.")
    fa <- Rsamtools::FaFile(genome_file,index=fai,gzindex=gzi)
    idx <- Rsamtools::scanFaIndex(fa)
    lens <- setNames(width(idx),as.character(seqnames(idx)))
    if(!length(lens) || anyDuplicated(names(lens))) stop("Nieprawidlowy indeks genomu.")
  }
  z <- unlist(introns,use.names=FALSE); owner <- rep(seq_len(n),counts)
  motif <- rep("unknown",length(z)); chr <- as.character(seqnames(z)); st <- as.character(strand(z))
  # Kontrola nazw i dlugosci kontigow. Nie naprawiamy nazw ani wspolrzednych.
  chr_missing <- setdiff(unique(chr),names(lens))
  if(length(chr_missing)) warning("Brak kontigow w genomie (motywy unknown): ",
                                  paste(head(chr_missing,20L),collapse=", "),
                                  if(length(chr_missing)>20L) " ..." else "")
  limit <- unname(lens[chr]); in_bounds <- !is.na(limit) & start(z)>=1L & end(z)<=limit
  outside <- sum(!is.na(limit) & !in_bounds)
  if(outside>0L) warning("Introny poza zakresem kontigu: ",outside,"; sprawdz assembly.")
  valid <- which(st %in% c("+","-") & width(z)>=4L & in_bounds)
  if(length(z) && !length(valid)) warning("Brak intronow z poprawnymi zakresami i znana nicia; wszystkie motywy unknown.")
  if(length(valid)) {
    if(engine=="biostrings") {
      # Views dziala na pojedynczym chromosomie. Grupujemy indeksy intronow,
      # aby uniknac petli po milionach intronow. Views nie kopiuje chromosomu;
      # materializujemy jedynie krotkie fragmenty porcji. Wynik wpisujemy
      # do pozycji vi, wiec zachowana jest oryginalna kolejnosc transkryptow.
      groups <- split(valid,chr[valid]); processed <- 0
      for(chrom in names(groups)) {
        ii <- groups[[chrom]]; subject <- genome[[chrom]]
        for(j in seq.int(1L,length(ii),by=chunk_size)) {
          vi <- ii[j:min(length(ii),as.double(j)+chunk_size-1)]
          left <- as.character(Views(subject,start=start(z)[vi],width=2L))
          right <- as.character(Views(subject,start=end(z)[vi]-1L,width=2L))
          motif[vi] <- classify_splice_motifs(left,right,st[vi])
        }
        processed <- processed+length(ii)
        if(progress_enabled) { cat(sprintf("  %s | %d/%d intronow (%.1f%%)\n",chrom,processed,length(valid),100*processed/length(valid))); flush.console() }
      }
    } else {
      # Zachowana sciezka V3: indeksowany odczyt fragmentow z dysku.
      # GRanges bez podanej nici => odczyt genomowy; RC tylko w funkcji wspolnej.
      open(fa); on.exit(close(fa),add=TRUE)
      for(j in seq.int(1L,length(valid),by=chunk_size)) {
        vi <- valid[j:min(length(valid),as.double(j)+chunk_size-1)]
        v <- z[vi]
        left <- GRanges(as.character(seqnames(v)),IRanges::IRanges(start(v),start(v)+1L))
        right <- GRanges(as.character(seqnames(v)),IRanges::IRanges(end(v)-1L,end(v)))
        a <- Rsamtools::scanFa(fa,param=left); b <- Rsamtools::scanFa(fa,param=right)
        motif[vi] <- classify_splice_motifs(a,b,st[vi])
        if(progress_enabled) { cat(sprintf("  %d/%d intronow\n",min(length(valid),as.double(j)+chunk_size-1),length(valid))); flush.console() }
      }
    }
  }
  count <- function(m) tabulate(owner[m],nbins=n)
  out$gt_ag <- count(motif=="GT-AG"); out$gc_ag <- count(motif=="GC-AG"); out$at_ac <- count(motif=="AT-AC")
  out$canonical_junctions <- out$gt_ag+out$gc_ag+out$at_ac
  out$unknown_junctions <- count(motif=="unknown")
  out$noncanonical_junctions <- counts-out$canonical_junctions-out$unknown_junctions
  tested <- counts-out$unknown_junctions
  out$noncanonical_fraction <- ifelse(tested>0,out$noncanonical_junctions/tested,NA_real_)
  # Jednoeksonowy transkrypt: liczniki 0, fraction=NA (mianownik 0).
  # Dla transkryptu z samymi unknown fraction=NA, nie 0.
  stopifnot(all(out$canonical_junctions>=0L),all(out$noncanonical_junctions>=0L),
            all(out$unknown_junctions>=0L),
            all(out$canonical_junctions+out$noncanonical_junctions+out$unknown_junctions==counts))
  out
}

# Jeden import DNA dla wszystkich zrodel. Genom jest lokalny w funkcji;
# po zwroceniu tabel nie pozostaje w globalnym srodowisku. Nie usuwamy
# obiektu genome, ktory uzytkownik ewentualnie wczytal samodzielnie.

# =============================================================================
# FUNKCJA 22/35: run_splice_analysis ----
# Moduł: Koordynator analizy splicingu | V4.1, linia 842
# Cel / metoda: W silniku Biostrings wczytuje genom raz dla wszystkich źródeł.
# Argumenty: introns_by_tx: lista źródeł, genome_file, engine, chunk_size
# Zwraca: Lista tabel per źródło; lokalny genom raz, NULL ścieżki wymusza none, brak źródeł daje
#   pustą listę.
# Uwagi: Nie przełącza silnika po błędzie; NULL genome_file wyłącza analizę.
# =============================================================================
run_splice_analysis <- function(introns_by_tx,genome_file,engine,chunk_size) {
  engine <- match.arg(engine,c("biostrings","rsamtools","none"))
  if(is.null(genome_file)) engine <- "none"
  g <- NULL; ans <- list()
  if(!length(introns_by_tx)) return(ans)
  if(engine=="biostrings") {
    g <- timed_step("07: import genomu Biostrings",read_genome_biostrings(genome_file))
    cat("  kontigi: ",length(g)," | nt: ",sum(as.double(width(g))),
        " | rozmiar obiektu: ",format(object.size(g),units="auto"),"\n",sep="")
  }
  for(src in names(introns_by_tx))
    ans[[src]] <- timed_step(paste(src,"07: motywy splicingowe [",engine,"]",sep=" "),
      calc_splice_features(introns_by_tx[[src]],genome_file,engine,g,chunk_size))
  ans
}

# Kontrola wynikow per zrodlo, nie per unikalny junction. NA przy wylaczonej
# analizie, zeby sum(NA,na.rm=TRUE) nie zasugerowalo braku noncanonical.
# Mianownik procentu: tylko introny z rozpoznanym motywem (ACGT na obu koncach).

# =============================================================================
# FUNKCJA 23/35: summarize_splice_features ----
# Moduł: Podsumowanie splicingu | V4.1, linia 861
# Cel / metoda: Agreguje wystąpienia intronów i sprawdza bilans resolved + unknown.
# Argumenty: features: tabela motywów, introns: te same introny, source: etykieta, engine:
#   silnik
# Zwraca: Jeden wiersz podsumowania wystąpień, liczniki NA przy none, procenty z jawnymi
#   mianownikami.
# Uwagi: Noncanonical_percent ma mianownik resolved; nie oznacza udziału wśród wszystkich
#   intronów.
# =============================================================================
summarize_splice_features <- function(features,introns,source,engine) {
  intron_n <- sum(as.double(lengths(introns)))
  sm <- function(v) if(engine=="none") NA_real_ else sum(as.double(v))
  ans <- data.frame(source=source,genome_engine=engine,transcripts=length(introns),
    introns=intron_n,gt_ag=sm(features$gt_ag),gc_ag=sm(features$gc_ag),at_ac=sm(features$at_ac),
    canonical=sm(features$canonical_junctions),noncanonical=sm(features$noncanonical_junctions),
    unknown=sm(features$unknown_junctions))
  ans$resolved <- ans$canonical+ans$noncanonical
  ans$noncanonical_percent <- ifelse(ans$resolved>0,100*ans$noncanonical/ans$resolved,NA_real_)
  ans$resolved_percent <- ifelse(intron_n>0,100*ans$resolved/intron_n,NA_real_)
  if(engine!="none") stopifnot(ans$resolved+ans$unknown==intron_n)
  ans
}

# 08: Bezpieczne dolaczanie 1:1, bez mnozenia rekordow i zmiany kolejnosci.

# =============================================================================
# FUNKCJA 24/35: join_by_tx ----
# Moduł: Integracja tabel | V4.1, linia 876
# Cel / metoda: Dopasowuje prawą tabelę przez match, zachowując kolejność lewej.
# Argumenty: x: lewa tabela z ID, y: prawa z unikalnym nie-NA ID, bez wspólnych innych nazw
# Zwraca: Data.frame o tej samej kolejności i liczbie wierszy co x, niedopasowane cechy NA.
# Uwagi: W obrębie jednego źródła; do łączenia REF/EX użyj record_id, nie samego transcript_id.
# =============================================================================
join_by_tx <- function(x,y) {
  if(anyNA(y$transcript_id) || anyDuplicated(y$transcript_id)) stop("Nieunikalny klucz tabeli cech.")
  cols <- setdiff(names(y),"transcript_id")
  if(length(intersect(names(x),cols))) stop("Powtorzone nazwy cech: ",paste(intersect(names(x),cols),collapse=", "))
  cbind(x, y[match(x$transcript_id,y$transcript_id),cols,drop=FALSE], row.names=NULL)
}

# 10: Statystyki grup. Dane GTF i FASTA raportowane oddzielnie; statystyki
# sekwencji/struktury dla rekordow obecnych w FASTA (porownywalny mianownik).

# =============================================================================
# FUNKCJA 25/35: calc_group_stats ----
# Moduł: Statystyki opisowe | V4.1, linia 885
# Cel / metoda: Podsumowuje katalog biologiczny z oddzielnymi licznikami FASTA i GTF.
# Argumenty: df: podzbiór katalogu, group_label: nazwa, total_fasta: mianownik wszystkich FASTA
#   źródła
# Zwraca: Jeden wiersz statystyk; cechy tylko dla has_fasta TRUE, n_gtf dla całego podzbioru.
# Uwagi: Nie wykonuje testów istotności ani nie dowodzi niezależności transkryptów.
# =============================================================================
calc_group_stats <- function(df, group_label, total_fasta) {
  x <- df[df$has_fasta %in% TRUE,,drop=FALSE]
  med <- function(z) if(any(!is.na(z))) median(z,na.rm=TRUE) else NA_real_
  avg <- function(z) if(any(!is.na(z))) mean(z,na.rm=TRUE) else NA_real_
  data.frame(group=group_label,n_gtf=sum(df$has_gtf),n_fasta=nrow(x),
    percent_fasta=if(total_fasta>0) 100*nrow(x)/total_fasta else NA_real_,
    n_genes=length(unique(na.omit(x$gene_id))),n_unique_sequences=length(unique(na.omit(x$sequence_group))),
    median_seq_length=med(x$seq_length),mean_seq_length=avg(x$seq_length),median_exons=med(x$exon_count),
    mean_exons=avg(x$exon_count),single_exon_percent=100*avg(x$exon_count==1),median_gc=med(x$gc_content),
    median_orf=med(x$max_orf_len),median_orf_coverage=med(x$orf_coverage),median_dist_pc=med(x$dist_to_pc),
    overlap_pc_percent=100*avg(x$overlap_pc),missing_structure_percent=if(nrow(x))100*mean(is.na(x$exon_count)) else NA_real_)
}

# 12: Dawna funkcja 1, rozszerzona o dane juz scharakteryzowane.
# Wariant z df: record_id, old_name, raw_group, seq_char (oraz opcjonalne metadane).
# raw_group: cds (historyczna nazwa roli PC), lnc_ext, nc, ex, ambiguous, annotation_missing.
# Deduplikacja NIE usuwa informacji z final_features. Zwraca audyt jako atrybut.

# =============================================================================
# FUNKCJA 26/35: load_and_dedup ----
# Moduł: QC i deduplikacja | V4.1, linia 902
# Cel / metoda: Usuwa identyczne EX znane w REF, odrzuca konflikty PC/NC oraz wybiera
#   reprezentantów.
# Argumenty: cds_file=NULL, nc_file=NULL, lnc_file=NULL, ex_file=NULL: legacy pojedyncze FASTA;
#   extract_lnc=TRUE, lnc_pattern="lncRNA|lnc_rna|long_non_coding": legacy regex;
#   dedup_mode="exact_seq"; df=NULL: preferowana gotowa tabela
# Zwraca: Data.frame eligible + attr(...,"dedup_audit") i attr(...,"extract_lnc"); w głównym
#   kodzie df ma record_id, old_name, raw_group, seq_char, source, is_lncrna.
# Uwagi: Preferowany df z jawnym is_lncrna; exact_seq chroni przed identycznymi sekwencjami
#   między kohortami, nie przed homologami. Audyt w atrybucie.
# =============================================================================
load_and_dedup <- function(cds_file=NULL,nc_file=NULL,lnc_file=NULL,ex_file=NULL,
                           extract_lnc=TRUE,lnc_pattern="lncRNA|lnc_rna|long_non_coding",
                           dedup_mode="exact_seq",df=NULL) {
  dedup_mode <- match.arg(dedup_mode,c("exact_seq","header_id","none"))
  if(is.null(df)) {
    read_to_df <- function(file,group) {
      if(is.null(file)) return(NULL)
      s <- read_fasta(file)
      data.frame(old_name=names(s),raw_group=group,seq_char=as.character(s))
    }
    df <- do.call(rbind,list(read_to_df(cds_file,"cds"),read_to_df(lnc_file,"lnc_ext"),
                            read_to_df(nc_file,"nc"),read_to_df(ex_file,"ex")))
    if(is.null(df)) stop("Nie podano sekwencji.")
    df$record_id <- paste0("legacy_",seq_len(nrow(df)))
  }
  stopifnot(all(c("record_id","old_name","raw_group","seq_char") %in% names(df)), !anyDuplicated(df$record_id))
  if(!all(df$raw_group %in% c("cds","lnc_ext","nc","ex","ambiguous","annotation_missing"))) stop("Nieznana raw_group")
  is_lnc <- if("is_lncrna" %in% names(df)) df$is_lncrna %in% TRUE else
    df$raw_group=="lnc_ext" | (df$raw_group=="nc" & grepl(lnc_pattern,df$old_name,ignore.case=TRUE))
  df$class <- df$raw_group
  df$class[df$raw_group %in% c("lnc_ext","nc")] <- if(extract_lnc) ifelse(is_lnc[df$raw_group %in% c("lnc_ext","nc")],"lnc","nc_other") else "nc"
  # Wszystkie referencje (tez ambiguous/missing) sluza do wykluczenia
  # identycznych EX, niezaleznie od tego czy zostana uzyte do uczenia.
  is_ex <- df$raw_group=="ex"
  reason <- rep("eligible",nrow(df))
  reason[is_ex & df$seq_char %in% df$seq_char[!is_ex]] <- "known_reference_exact"
  reason[df$raw_group %in% c("ambiguous","annotation_missing")] <- "not_labeled_for_training"
  # Identyczna sekwencja o sprzecznych etykietach PC vs NC: nie rozstrzygamy
  # biologii arbitralnie. Wykluczamy obie z treningu, zachowujac w audycie.
  pos <- df$class %in% c("lnc","nc_other","nc"); neg <- df$class=="cds"
  conflict <- intersect(df$seq_char[pos],df$seq_char[neg])
  reason[(pos|neg) & df$seq_char %in% conflict] <- "conflicting_labels"
  # W A identyczne lnc vs nc_other ma niejednoznaczna etykiete w ML;
  # zachowujemy dotychczasowy priorytet lnc, ale zapisujemy odrzucenie kopii.
  eligible <- which(reason=="eligible")
  ord <- eligible[order(match(df$raw_group[eligible],c("cds","lnc_ext","nc","ex")))]
  key <- if(dedup_mode=="header_id") extract_transcript_ids(df$old_name,"exact") else df$seq_char
  # Dla header_id uwzgledniamy source jesli dostepne: MSTRG i Ensembl to osobne przestrzenie.
  if(dedup_mode=="header_id" && "source" %in% names(df)) key <- paste(df$source,key,sep="::")
  representative <- rep(NA_character_,nrow(df)); representative[ord] <- df$record_id[ord]
  if(dedup_mode!="none") {
    first <- match(key[ord],key[ord]); dup <- duplicated(key[ord]); representative[ord] <- df$record_id[ord[first]]
    reason[ord[dup]] <- "duplicate"
  }
  audit <- data.frame(record_id=df$record_id,raw_group=df$raw_group,class=df$class,
                      representative_record_id=representative,reason=reason,stringsAsFactors=FALSE)
  out <- df[ord[reason[ord]=="eligible"],,drop=FALSE]
  attr(out,"dedup_audit") <- audit; attr(out,"extract_lnc") <- extract_lnc
  out
}

# 12: Dawna funkcja 2; szybka inspekcja przed reczna decyzja A/B.

# =============================================================================
# FUNKCJA 27/35: inspect_counts ----
# Moduł: Inspekcja puli | V4.1, linia 954
# Cel / metoda: Wyświetla klasy oraz przyczyny z audytu.
# Argumenty: df: wynik load_and_dedup
# Zwraca: Drukuje klasy i audyt, niewidocznie zwraca table(class).
# Uwagi: Nie zmienia df, nie podejmuje decyzji A/B za użytkownika.
# =============================================================================
inspect_counts <- function(df) {
  print(table(Klasa=df$class,useNA="ifany"))
  audit <- attr(df,"dedup_audit"); if(!is.null(audit)) print(table(audit$reason,audit$class))
  invisible(table(df$class))
}

# 13: Orientacyjny kalkulator liczebnosci. EPP dotyczy parametrow modelu,
# nie prostego liczenia kolumn. Zwraca spodziewana pule ograniczajacej klasy.
# Nie symuluje limitow ani rzeczywistych zaokraglen w split_datasets().

# =============================================================================
# FUNKCJA 28/35: estimate_sample_size ----
# Moduł: Planowanie liczebności | V4.1, linia 963
# Cel / metoda: Heurystyka EPV i przybliżony rozmiar klasy ograniczającej.
# Argumenty: p: liczba parametrów, epv=c(10,15,20), cp_stage_prop=.4, ml_tt_prop=.75
# Zwraca: Plan orientacyjny per scenariusz, nie uwzględnia rzeczywistych limitów i strat.
# Uwagi: Nie jest analizą mocy ani gwarancją stabilności modelu; pomija limity i balansowanie.
# =============================================================================
estimate_sample_size <- function(p,epv=c(10,15,20),cp_stage_prop=.4,ml_tt_prop=.75) {
  stopifnot(p>0,all(epv>0),cp_stage_prop>0,cp_stage_prop<1,ml_tt_prop>0,ml_tt_prop<1)
  target <- ceiling(p*epv)
  data.frame(parameters=p,epv=epv,target_ml_train_per_class=target,
             approximate_input_per_limiting_class=ceiling(target/((1-cp_stage_prop)*ml_tt_prop)))
}

# 14: Dawna funkcja 3. Ten sam schemat stratyfikowanego losowania, limitow
# i balansowania. Jawna sciezka A/B, kontrola parametrow i pustych kohort.

# =============================================================================
# FUNKCJA 29/35: split_datasets ----
# Moduł: Główny podział CP/ML/EX | V4.1, linia 972
# Cel / metoda: Losowanie stratyfikowane wg klas, następnie train/test, limity na role i
#   opcjonalne balansowanie train.
# Argumenty: df: eligible, prefix="Species", seed=123, cp_stage_prop=.5, cp_tt_prop=.8,
#   ml_tt_prop=.8, max_n_cp=Inf, max_n_ml=Inf, balance_train=TRUE, ml_neg_mode="cds_only",
#   extract_lnc=attr(df,"extract_lnc")
# Zwraca: Lista seqs, legend z ID/rolą/przydziałem/keep. Uwaga: domyślne argumenty funkcji
#   różnią się od konfiguracji skryptu!
# Uwagi: A1: ML lnc vs PC; A2: lnc vs PC+inne NC; B: NC vs PC. EX tylko inference. Zmienia stan
#   RNG przez set.seed; split transkryptowy, nie genowy.
# =============================================================================
split_datasets <- function(df,prefix="Species",seed=123,cp_stage_prop=.5,cp_tt_prop=.8,ml_tt_prop=.8,
                           max_n_cp=Inf,max_n_ml=Inf,balance_train=TRUE,ml_neg_mode="cds_only",
                           extract_lnc=attr(df,"extract_lnc")) {
  ml_neg_mode <- match.arg(ml_neg_mode,c("cds_only","cds_and_nc_other"))
  props <- c(cp_stage_prop,cp_tt_prop,ml_tt_prop)
  stopifnot(all(is.finite(props)&props>0&props<1),all(c(max_n_cp,max_n_ml)>0),
            all(c(max_n_cp,max_n_ml)==floor(c(max_n_cp,max_n_ml))),
            is.logical(extract_lnc),length(extract_lnc)==1L,!is.na(extract_lnc),
            is.logical(balance_train),length(balance_train)==1L,!is.na(balance_train))
  expected <- if(extract_lnc) c("cds","lnc","nc_other","ex") else c("cds","nc","ex")
  if(!all(df$class %in% expected)) stop("Niezgodna sciezka A/B.")
  if(!all(c("cds",if(extract_lnc) "lnc" else "nc") %in% df$class)) stop("Brak wymaganej klasy. Wybierz recznie inna sciezke lub dane.")
  set.seed(seed)
  df$ID <- ave(df$class,df$class,FUN=function(x) paste(prefix,x,sprintf("%07d",seq_along(x)),sep="_"))
  df$stage <- ifelse(df$class=="ex","inference",NA_character_)
  df$tt_set <- ifelse(df$class=="ex","predict",NA_character_)
  df$keep <- TRUE; df$role <- ifelse(df$class=="ex","unknown",NA_character_)
  df$drop_reason <- NA_character_
  split_exact <- function(n,labels,prop) {
    if(n==0L) return(character())
    n1 <- round(n*prop); sample(c(rep(labels[1],n1),rep(labels[2],n-n1)))
  }
  for(cl in setdiff(unique(df$class),"ex")) {
    i <- which(df$class==cl); df$stage[i] <- split_exact(length(i),c("cp","ml"),cp_stage_prop)
    for(st in c("cp","ml")) {
      j <- i[df$stage[i]==st]; p <- if(st=="cp") cp_tt_prop else ml_tt_prop
      df$tt_set[j] <- split_exact(length(j),c("train","test"),p)
    }
  }
  df$cohort <- ifelse(df$class=="ex","ex_inference",paste(df$class,df$stage,df$tt_set,sep="_"))
  df$role[df$class=="cds"] <- "neg"
  if(extract_lnc) {
    df$role[df$stage=="cp" & df$class %in% c("lnc","nc_other")] <- "pos"
    df$role[df$stage=="ml" & df$class=="lnc"] <- "pos"
    i <- which(df$stage=="ml" & df$class=="nc_other")
    if(ml_neg_mode=="cds_only") {df$keep[i]<-FALSE; df$drop_reason[i]<-"ml_nc_other_excluded"} else df$role[i]<-"neg"
  } else df$role[df$class=="nc"] <- "pos"
  for(st in c("cp","ml")) {
    limit <- if(st=="cp") max_n_cp else max_n_ml; p <- if(st=="cp") cp_tt_prop else ml_tt_prop
    for(tt in c("train","test")) {
      lim <- floor(limit*(if(tt=="train") p else (1-p)))
      pos <- which(df$stage==st & df$tt_set==tt & df$role=="pos" & df$keep)
      neg <- which(df$stage==st & df$tt_set==tt & df$role=="neg" & df$keep)
      target <- if(tt=="train" && balance_train) min(length(pos),length(neg),lim) else min(max(length(pos),length(neg)),lim)
      for(i in list(pos,neg)) if(length(i)>target) {
        drop <- i[sample.int(length(i),length(i)-target)]
        df$keep[drop] <- FALSE; df$drop_reason[drop] <- "cap_or_balance"
      }
    }
  }
  for(st in c("cp","ml")) for(tt in c("train","test")) {
    roles <- df$role[df$stage==st & df$tt_set==tt & df$keep]
    if(!all(c("pos","neg") %in% roles)) stop("Pusta klasa w ",st,"_",tt,". Zmien proporcje/limity/dane.")
  }
  all_seqs <- DNAStringSet(df$seq_char); names(all_seqs) <- df$ID; df$seq_char <- NULL
  list(seqs=all_seqs,legend=df)
}

# 14: Dawna funkcja 4. which() zapobiega zwracaniu NA z wykluczonych rol.

# =============================================================================
# FUNKCJA 30/35: extract_subset ----
# Moduł: Wybór kohorty | V4.1, linia 1031
# Cel / metoda: Filtruje legendę i zwraca odpowiadające sekwencje bez ponownego losowania.
# Argumenty: wynik: split, stage_name: cp/ml/inference, tt_name=NULL: train/test/predict lub
#   brak filtra, role_name=NULL: pos/neg/unknown lub brak filtra, only_kept=TRUE
# Zwraca: DNAStringSet pasujący do maski; which usuwa NA; FALSE może zwrócić odrzucone rekordy.
# Uwagi: Domyślnie only_kept=TRUE; role pos/neg zależą od etapu i ścieżki.
# =============================================================================
extract_subset <- function(wynik,stage_name,tt_name=NULL,role_name=NULL,only_kept=TRUE) {
  df <- wynik$legend; mask <- df$stage==stage_name
  if(!is.null(tt_name)) mask <- mask & df$tt_set==tt_name
  if(!is.null(role_name)) mask <- mask & df$role==role_name
  if(only_kept) mask <- mask & df$keep
  wynik$seqs[df$ID[which(mask)]]
}

# 15: Wszystkie 10 par 5 zbiorow, ID oraz IDENTYCZNE SEKWENCJE.

# =============================================================================
# FUNKCJA 31/35: validate_subsets ----
# Moduł: Walidacja rozłączności | V4.1, linia 1040
# Cel / metoda: Porównuje każdą parę nazwanych zbiorów po ID i pełnej sekwencji.
# Argumenty: sets: nazwana lista co najmniej 2 DNAStringSet
# Zwraca: Data.frame dla każdej pary: set1,set2,shared_ids,shared_sequences. Nie sprawdza
#   duplikatów wewnątrz — to osobny kod 15.
# Uwagi: Raportuje, nie zatrzymuje samodzielnie analizy; nie sprawdza homologii ani nakładania
#   genów.
# =============================================================================
validate_subsets <- function(sets) {
  pairs <- combn(names(sets),2,simplify=FALSE)
  do.call(rbind,lapply(pairs,function(p) data.frame(set1=p[1],set2=p[2],
    shared_ids=length(intersect(names(sets[[p[1]]]),names(sets[[p[2]]]))),
    shared_sequences=length(intersect(as.character(sets[[p[1]]]),as.character(sets[[p[2]]]))))))
}

# 16: Eksport TSV i FASTA. Puste FASTA zapisujemy jako pusty plik gzip.

# =============================================================================
# FUNKCJA 32/35: write_tsv ----
# Moduł: Eksport tabel | V4.1, linia 1048
# Cel / metoda: Zapis TSV z nagłówkiem, UTF-8 i NA.
# Argumenty: x: tabela, file: istniejący katalog + nazwa pliku
# Zwraca: Efekt uboczny: write.table, UTF-8; nie tworzy katalogu.
# Uwagi: Katalog nadrzędny musi istnieć; funkcja nie chroni przed nadpisaniem.
# =============================================================================
write_tsv <- function(x,file) write.table(x,file,sep="\t",row.names=FALSE,quote=TRUE,na="NA",fileEncoding="UTF-8")

# =============================================================================
# FUNKCJA 33/35: write_fasta ----
# Moduł: Eksport sekwencji | V4.1, linia 1049
# Cel / metoda: Zapis FASTA gzip; dla pustego zbioru tworzy pusty gzip.
# Argumenty: x: DNAStringSet, file: ścieżka
# Zwraca: Zapis gzip; pusty x tworzy pusty gzip.
# Uwagi: Katalog musi istnieć; stosuj rozszerzenie .fa.gz.
# =============================================================================
write_fasta <- function(x,file) {
  if(length(x)) writeXStringSet(x,file,compress=TRUE) else {con<-gzfile(file,"wb");close(con)}
}

# V3: wspolny pomiar czasu etapow; argument expr jest obliczany tylko raz.

# =============================================================================
# FUNKCJA 34/35: timed_step ----
# Moduł: Pomiar czasu | V4.1, linia 1054
# Cel / metoda: Wymusza obliczenie expr jeden raz i zwraca wartość.
# Argumenty: label: nazwa etapu, expr: wyrażenie R
# Zwraca: Wartość expr (force tylko raz); jeśli progress_enabled, wypisuje elapsed; nie zapisuje
#   raportu czasu ani nie przewiduje ETA.
# Uwagi: progress_enabled steruje wypisywaniem czasu; nie jest estymatorem ETA.
# =============================================================================
timed_step <- function(label, expr) {
  if (progress_enabled) { cat("\n",label," ...\n",sep=""); flush.console() }
  t <- proc.time()[["elapsed"]]; result <- force(expr)
  if (progress_enabled) { cat(sprintf("  OK | %.2f s\n",proc.time()[["elapsed"]]-t)); flush.console() }
  result
}

# V3: porcje ograniczone liczba rekordow i suma nt. Jedna bardzo dluga
# sekwencja moze przekroczyc limit nt, ale nigdy nie tniemy jej na fragmenty.
# Nie zmienia to biologii ORF, PAS ani k-merow na granicach porcji.

# =============================================================================
# FUNKCJA 35/35: sequence_chunks ----
# Moduł: Porcjowanie sekwencji | V4.1, linia 1064
# Cel / metoda: Sumy prefiksowe i limit liczby rekordów oraz sumy nt.
# Argumenty: s: sekwencje, max_n=3000L, max_nt=8000000
# Zwraca: Lista kolejnych wektorów indeksów, pusta dla pustego wejścia; rekord dłuższy od max_nt
#   sam w porcji.
# Uwagi: Nie tnie pojedynczego transkryptu; wyjątkowo jedna sekwencja może przekroczyć max_nt.
# =============================================================================
sequence_chunks <- function(s, max_n=3000L, max_nt=8000000) {
  w <- as.double(width(s)); n <- length(w)
  if(!n) return(list())
  # Sumy prefiksowe; przeszukujemy co najwyzej max_n kolejnych rekordow.
  # Petla biegnie po porcjach, nie po transkryptach. Limit nt jest scisly,
  # z wyjatkiem pojedynczego transkryptu dluzszego niz max_nt.
  cs <- c(0,cumsum(w)); i <- 1L; k <- 0L; ans <- list()
  while (i<=n) {
    j <- min(n,i+max_n-1L)
    candidates <- i:j
    take <- max(1L,findInterval(cs[i]+max_nt,cs[candidates+1L]))
    k <- k+1L; ans[[k]] <- i:(i+take-1L); i <- i+take
  }
  ans
}


# KONIEC BIBLIOTEKI — dalszy kod wykonawczy należy uruchomić osobno.
