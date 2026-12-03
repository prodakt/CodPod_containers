# CodPod V4.2 | Reference Extractor (bez treningu i bez losowania)
# Uruchom przez source(); najpierw ustaw sekcje 00. Oryginaly nie sa zmieniane.
# Wymagane: Biostrings, rtracklayer, GenomicRanges oraz biblioteka V4.1.
# Tryb preflight_only TRUE nie tworzy katalogu ani plikow.

# 00. KONFIGURACJA: pelne transkrypty, NIE CDS. Wszystkie pliki z jednego wydania.
functions_file <- "prepare_dataset_v4.1_functions.R"
ref_fasta <- c("Mus_musculus.GRCm39.cdna.all.fa.gz", "Mus_musculus.GRCm39.ncrna.fa.gz")
ref_gtf <- "Mus_musculus.GRCm39.115.gtf.gz"
ref_id_mode <- "ensembl" # exact zachowuje wszystkie sufiksy; ensembl usuwa tylko wersje ENS...T
organism <- "Mus musculus"
assembly <- "GRCm39"
reference_release <- "Ensembl 115"
out_dir <- "Mus_GRCm39_115_reference_prepared"
preflight_only <- TRUE
# Strict: PC = protein_coding; LNC = lncRNA. Pozostale biotypy mozna dodac jawnie.
pc_biotypes <- "protein_coding"
lncrna_biotypes <- "lncRNA"
short_ncrna_biotypes <- c("miRNA","snRNA","snoRNA","rRNA","sRNA","scaRNA","scRNA","misc_RNA","ribozyme","vault_RNA","Y_RNA","Mt_rRNA","Mt_tRNA","tRNA")
# 01. Zaladuj biblioteke, ale zachowaj wybrane slowniki zamiast domyslnych V4.1.
profile <- list(pc=pc_biotypes,lnc=lncrna_biotypes,nc=short_ncrna_biotypes)
source(functions_file,encoding="UTF-8")
pc_biotypes <- profile$pc; lncrna_biotypes <- profile$lnc; short_ncrna_biotypes <- profile$nc
all_ncrna_biotypes <- unique(c(lncrna_biotypes,short_ncrna_biotypes))
# Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
stopifnot(length(pc_biotypes)>0L,length(all_ncrna_biotypes)>0L,!anyDuplicated(c(pc_biotypes,lncrna_biotypes,short_ncrna_biotypes)))
# Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
if(!requireNamespace("rtracklayer",quietly=TRUE)) stop("Zainstaluj rtracklayer.")
paths <- c(ref_fasta,ref_gtf,functions_file)
# Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
if(any(!file.exists(paths)|dir.exists(paths)|file.access(paths,4)!=0L)) stop("Brak plikow; sprawdz getwd() i sciezki.")
# Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
if(anyDuplicated(normalizePath(ref_fasta,mustWork=TRUE))) stop("Ten sam FASTA podano kilka razy.")
# Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
if(any(grepl("[.](cds|pep)([.]all)?[.](fa|fasta)([.](gz|bgz))?$|[.]dna(_sm|_rm)?[.]",basename(ref_fasta),ignore.case=TRUE))) stop("Uzyj pelnego cDNA, nie CDS/pep/DNA genomowego.")
# Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
if(!preflight_only && dir.exists(out_dir) && length(list.files(out_dir,all.files=TRUE,no..=TRUE))) stop("Katalog wynikowy nie jest pusty.")
# 00A. DIAGNOSTYKA ID I KLASY (V4.2) -------------------------------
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
  # Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
  if(a$matched==0L || a$fasta_collisions || a$gtf_collisions)
    # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
    stop("PREFLIGHT FAIL: ",src," ID mode=",selected,"; porownaj tabele. Alternatywa ",b$mode,
      " ma ",b$matched," wspolnych ID. Zmien odpowiedni ref_id_mode/ex_id_mode i uruchom od poczatku.",call.=FALSE)
  # Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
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
# 02. Import FASTA/GTF. Funkcja V4.1 scala identyczne rekordy w wielu plikach.
f0 <- read_reference_fastas(ref_fasta,ref_id_mode); s <- f0$seqs
f <- data.frame(transcript_id=extract_transcript_ids(names(s),ref_id_mode),fasta_id=extract_transcript_ids(names(s),"exact"),original_header=names(s),fasta_files=f0$fasta_files,seq_length=width(s))
gr <- rtracklayer::import(ref_gtf,format="gtf")
raw_gtf <- gtf_field(gr,"transcript_id")
id_scores <- codpod_id_check(names(s),raw_gtf,ref_id_mode,"reference")
m <- get_tx_meta(gr,ref_id_mode)
# 03. Pelna unia FASTA/GTF oraz zgodnosc dlugosci i wersji.
q <- join_by_tx(join_by_tx(data.frame(transcript_id=union(f$transcript_id,m$transcript_id)),f),m)
q$has_fasta <- q$transcript_id %in% f$transcript_id; q$has_gtf <- q$transcript_id %in% m$transcript_id
ex <- get_exons_by_tx(gr,ref_id_mode,engine="gtf"); z <- flat_exons(ex)
# Sumujemy dlugosci eksonow, nie rozpietosc genomowa z intronami.
ss <- rowsum(matrix(as.double(width(z$z)),ncol=1L),z$owner,reorder=TRUE)
lens <- rep(NA_real_,length(ex)); lens[as.integer(rownames(ss))] <- ss[,1L]
q$tx_length <- lens[match(q$transcript_id,names(ex))]
q$length_match <- ifelse(is.na(q$seq_length)|is.na(q$tx_length),NA,q$seq_length==q$tx_length)
# Funkcja version: argumenty sa danymi lokalnymi; wynik sluzy kolejnym operacjom.
version <- function(v) ifelse(grepl("^ENS[A-Z]*T[0-9]+[.][0-9]+$",v),sub("^.*[.]","",v),NA_character_)
fv <- version(q$fasta_id); gv <- q$transcript_version; gv[is.na(gv)] <- version(q$gtf_transcript_id)[is.na(gv)]
q$version_match <- ifelse(is.na(fv)|is.na(gv),NA,fv==gv)
q$raw_class <- codpod_raw_class(q$transcript_biotype)
q$biological_group <- unname(c(cds="protein_coding",lnc_ext="lncRNA",nc="other_ncRNA",ambiguous="ambiguous",annotation_missing="annotation_missing")[q$raw_class])
# Osobne klasy QC: tylko para FASTA+GTF z poprawna dlugoscia moze trafic do czystego zestawu.
q$export_group <- q$biological_group
q$export_group[!q$has_fasta] <- "gtf_only"
q$export_group[q$has_fasta & !q$has_gtf] <- "fasta_only"
q$export_group[q$has_fasta & q$has_gtf & (!(q$length_match %in% TRUE)|q$version_match %in% FALSE)] <- "qc_failed"
coverage <- calc_fasta_coverage(f,m,"reference")
classification_summary <- as.data.frame(table(q$export_group),stringsAsFactors=FALSE); names(classification_summary) <- c("group","n")
print(coverage,row.names=FALSE); print(classification_summary,row.names=FALSE); print(table(q$version_match,useNA="ifany"))
# Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
if(!any(q$export_group=="protein_coding") || !any(q$export_group %in% c("lncRNA","other_ncRNA"))) stop("Brak czystej klasy PC lub NC. Sprawdz slowniki i dane.")
# Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
if(preflight_only) {
  # Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
  if(interactive()) { View(classification_summary); View(q); View(coverage) }
  message("PREFLIGHT: nie zapisano plikow. Sprawdz wyniki, ustaw preflight_only <- FALSE i uruchom ponownie.")
} else {
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE); stopifnot(dir.exists(out_dir))
  # 04. Zachowujemy wszystkie typy rekordow GTF nalezace do transkryptu.
  # Rekordy gene dolaczamy tylko dla wybranych genow; oryginalny zakres genu pozostaje.
  gid <- gtf_field(gr,"gene_id"); typ <- gtf_field(gr,"type")
  tid <- extract_transcript_ids(raw_gtf,ref_id_mode)
  # Petla: wykonaj ponizsza operacje dla kazdego elementu wskazanej kolekcji.
  for(group in unique(q$export_group)) {
    a <- q[q$export_group==group,,drop=FALSE]; target <- file.path(out_dir,group)
    dir.create(target,showWarnings=FALSE)
    # Zachowujemy oryginalne naglowki i sekwencje; brak deduplikacji sekwencji.
    fi <- match(a$transcript_id[a$has_fasta],f$transcript_id)
    # Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
    if(length(fi)) write_fasta(s[fi],file.path(target,paste0(group,".fa.gz")))
    # W GTF wybieramy rekordy transkryptow i rekordy nadrzednych genow.
    gi <- unique(na.omit(a$gene_id[a$has_gtf])); ti <- a$transcript_id[a$has_gtf]
    sel <- which((!is.na(tid)&tid %in% ti) | (typ=="gene" & !is.na(gid)&gid %in% gi))
    # Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
    if(length(sel)) {
      gf <- file.path(target,paste0(group,".gtf.gz")); tmp <- tempfile(fileext=".gtf")
      rtracklayer::export(gr[sel],tmp,format="gtf")
      # Kompresja strumieniowa bez trzymania calego GTF jako tekst w pamieci.
      local({ input <- file(tmp,"rb"); output <- gzfile(gf,"wb")
        tryCatch({repeat { buf <- readBin(input,"raw",n=1048576L); if(!length(buf)) break; writeBin(buf,output) }},finally={close(input);close(output)})
      }); unlink(tmp)
      # Ponowny import sprawdza realnie zapisany GTF, a nie tylko maske w pamieci.
      check <- get_tx_meta(rtracklayer::import(gf,format="gtf"),ref_id_mode)
      # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
      stopifnot(setequal(check$transcript_id,ti))
      # Zachowane biotypy i gene_id musza odpowiadac oryginalnym rekordom.
      ii <- match(check$transcript_id,m$transcript_id)
      stopifnot(identical(check$transcript_biotype,m$transcript_biotype[ii]),
                identical(check$gene_id,m$gene_id[ii]))
    }
    # Warunek: sprawdz wymaganie przed wykonaniem kolejnej operacji.
    if(length(fi)) {
      check_s <- read_fasta(file.path(target,paste0(group,".fa.gz")))
      # Kontrola: niespelnione zalozenie wymaga sprawdzenia danych lub konfiguracji.
      stopifnot(identical(names(check_s),names(s[fi])),identical(as.character(check_s),as.character(s[fi])))
    }
  }
  # 05. Raporty: pelna unia, slownik, pochodzenie i sumy kontrolne.
  write_tsv(q,file.path(out_dir,"reference_classification.tsv"))
  write_tsv(coverage,file.path(out_dir,"fasta_gtf_coverage.tsv"))
  write_tsv(classification_summary,file.path(out_dir,"classification_summary.tsv"))
  write_tsv(id_scores,file.path(out_dir,"id_mode_comparison.tsv"))
  write_tsv(data.frame(transcript_biotype=c(pc_biotypes,lncrna_biotypes,short_ncrna_biotypes),group=rep(c("pc","lnc","nc"),c(length(pc_biotypes),length(lncrna_biotypes),length(short_ncrna_biotypes)))),file.path(out_dir,"biotype_dictionary.tsv"))
  write_tsv(data.frame(path=paths,md5=unname(tools::md5sum(paths))),file.path(out_dir,"input_checksums.tsv"))
  dput(list(organism=organism,assembly=assembly,reference_release=reference_release,ref_fasta=ref_fasta,ref_gtf=ref_gtf,ref_id_mode=ref_id_mode,profile=profile),file=file.path(out_dir,"run_config.R"))
  capture.output(sessionInfo(),file=file.path(out_dir,"sessionInfo.txt"))
  message("Ekstrakcja zakonczona. Zachowaj oryginalny pelny REF do eliminowania identycznych EX i kontekstu genomowego.")
}
