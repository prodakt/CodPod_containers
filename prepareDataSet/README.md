# CodPod — Dataset Preparation V4.2

## Cel aktualizacji

V4.2 rozdziela inspekcję, kwalifikację biologiczną referencji, podział CP/ML oraz charakterystykę. Bezpośrednią przyczyną jest wynik myszy GRCm39, Ensembl 115: 275 134 rekordy FASTA, 278 396 rekordów GTF, 57 613 konfliktów między deklaracją klasy FASTA a przyjętym słownikiem. `cdna.all` nie jest automatycznie czystą klasą protein-coding. Nie wolno używać niezweryfikowanych poprzednich kohort do benchmarku strict.

## 1. Instalacja / układ repozytorium

W `prepareDataSet/docs/` podmień cztery istniejące HTML i dodaj `codpod_reference_extractor.html`. Pozostałe pliki R i ten dokument umieść w `prepareDataSet/`. Biblioteka `prepare_dataset_v4.1_functions.R` w paczce jest identyczna bajtowo z dotychczasową. Nie jest konieczna podmiana istniejącej kopii. Nie uruchamiaj `source()` pełnego starego pipeline'u tylko w celu załadowania funkcji.

## 2. Kolejność pracy

1. Otwórz `index.html`, następnie FASTA–GTF Inspector. Wybierz **pełny** referencyjny cDNA i ncRNA z tego samego release oraz GTF. Możesz użyć pola mieszanego (bez deklaracji etykiet) lub oddzielnych deklaracji PC/lncRNA/NC w celu audytu. EX FASTA i EX GTF wybieraj oddzielnie.
2. Sprawdź porównanie trybów ID, błędy długości, wersji, kolizje i klasy. Uzupełnij metadane. Pobierz `validated_reference_profile.tsv`. Liczebności z przeglądarki są przed deduplikacją sekwencji; nie są gwarantowanymi liczebnościami kohort.
3. Opcjonalnie otwórz Reference Extractor. Importuj profil lub edytuj słownik. Wpisz lokalne ścieżki widoczne w R. Uruchom wygenerowany `prepare_reference_v4.2.R` najpierw z `preflight_only <- TRUE`. Po kontroli przełącz na FALSE i uruchom od początku.
4. W Dataset Calculator ustaw wejście, profil, zakres analiz, A1/A2/B, jednostkę podziału, limity i mapę eksportu. W Ensembl Calculator podaj oryginalną pełną referencję FASTA+GTF; nie trzeba fizycznie wydzielać klas, ponieważ przypisuje je według GTF. W Custom FASTA można użyć przygotowanych, czystych FASTA i pełnego GTF, albo wszystkich FASTA z klasyfikacją GTF. Jeśli używasz profilu TSV, kliknij **Zastosuj metadane z Inspectora**; ścieżki R wpisz samodzielnie.
5. W RStudio `source("prepare_dataset_v4.1_functions.R", encoding="UTF-8")`; następnie uruchom wygenerowany skrypt z `preflight_only <- TRUE`. Obejrzyj raporty i upewnij się, że obie klasy istnieją we wszystkich czterech kohortach. Dopiero po akceptacji ustaw FALSE, wybierz nowy/pusty `out_dir` i uruchom od początku. Preflight R kalkulatora obejmuje rzeczywisty split kontrolny, nie charakterystykę Full.
6. Po właściwym uruchomieniu sprawdź raporty QC i legendę; dopiero potem trening CP. Pamiętaj, że `2CPredict` łączy kohorty, a model ML ma osobny test.

## 3. Parametry i diagnostyka

| Parametr | Znaczenie i kontrola |
|---|---|
| `ref_fasta`, `ref_gtf` | Pełne transkrypty i odpowiadający GTF; nie `cds.all`, białka ani DNA genomowe. Klasyczny Ensembl: cDNA + ncRNA, nowy Ensembl: zestaw łączny, jeżeli tak udostępniony. |
| `ref_id_mode` | `ensembl` usuwa wyłącznie końcowy numer wersji standardowego ENS...T. `exact` zachowuje sufiks. Porównaj oba w Inspectorze; nie usuwaj wersji w celu zamaskowania niezgodności release. |
| `ex_id_mode` | `exact` zwykle dla MSTRG.1.1 oraz eksperymentalnych ID; sprawdź rzeczywiste nagłówki i GTF. |
| `label_mode` (Custom) | UI Auto wybiera GTF, jeśli jest podany; inaczej files. `gtf`: wszystkie pola REF są listą FASTA. `files`: pola są deklaracjami biologicznymi, GTF (jeśli dostarczono) blokuje konflikty. |
| `pc_biotypes`, `lncrna_biotypes`, `short_ncrna_biotypes` | Rozłączne listy. Strict: PC = protein_coding, LNC = lncRNA, inne NC według jawnej listy. Extended: wcześniejsze listy V4.1. Custom: import/edycja list. Biotyp transkryptu, nie genu, decyduje o treningu. |
| `exclude_length_mismatch` (Ensembl) | TRUE: wyklucz z treningu REF długość niezgodną lub niemożliwą do zweryfikowania. Custom z GTF stosuje ten warunek obowiązkowo. Jawna niezgodność wersji REF zawsze wyklucza; brak informacji o wersji sam nie wyklucza. EX pozostaje unknown, rozbieżności raportowane. |
| `extract_lnc`, `ml_neg_mode` | A1: CP NC vs PC, ML lncRNA vs PC. A2: CP NC vs PC, ML lncRNA vs PC + inne NC. B: NC vs PC w CP i ML. Nie zmieniaj ścieżki wyłącznie w celu ominięcia błędu klasy. |
| `split_unit` | `transcript` zachowuje sposób losowania V4.1; nowy `gene` losuje gene_id do jednej z czterech kohort, wymaga znanego ID genu dla każdej kwalifikowanej referencji. Proporcje są przybliżone, limity mogą zmniejszyć wynik. Maks. 100 prób uzyskania klas w każdej kohorcie. To nie jest podział klastrowy homologów. |
| `max_n_cp`, `max_n_ml` | Limity na rolę łącznie train+test, a nie liczba wszystkich sekwencji. Test otrzymuje resztę limitu po train; poprawka błędu 1999 zamiast 2000. `Inf` bez limitu. |
| `ex_scope` | Opis źródła EX, nie filtr nowych intronów/transkryptów. EX nie jest oznaczonym zbiorem testowym. |
| `genome_engine`, `genome_fasta` | Full: Biostrings (zalecany dla sprawdzonej konfiguracji Windows), Rsamtools (wymaga właściwego indeksu) lub none. Genom i GTF muszą być tym samym assembly. |
| `large_format` | Full: tsv, tsv.gz, rds lub none (pomija dodatkowe duże tabele, ale zapisuje transcript_features.rds). Małe raporty nadal TSV. |
| `preflight_only` | TRUE nie tworzy wyników. FALSE wykonuje właściwy zapis. Po zmianie ID lub profilu zawsze uruchom od początku. |

### Przykład błędu `PREFLIGHT FAIL: brak wspólnych ID`

W Twoim przykładzie REF `exact` dawał 0 wspólnych ID, `ensembl` 275 134. Nowa kontrola drukuje oba wyniki i sugeruje parametr do poprawy. Nie zmienia trybu automatycznie (ryzyko scalenia różnych wersji).

### Konflikt etykiet

`label_audit` pokazuje deklarowaną klasę pliku oraz klasę ze słownika GTF. Gdy `label_mode="files"`, konflikt zatrzymuje skrypt przed zapisem/treningiem. W trybie GTF rozbieżność pierwotnej deklaracji jest raportowana (`file_label_conflict`), ale etykieta aktywna pochodzi z GTF. Rekordy niejednoznaczne, nieadnotowane i z błędem QC nie kwalifikują się do treningu, lecz ich sekwencje pozostają w pełnym REF do wykluczania dokładnych kopii EX. Jeśli ten sam ID został zgodnie scalony z kilku plików, jego deklaracja plikowa może być nieustalona; biotyp GTF pozostaje wiążący.

## 4. Reference Extractor — pliki

`protein_coding/`, `lncRNA/`, `other_ncRNA/` zawierają pary FASTA i GTF tylko dla dopasowanych rekordów o zgodnej długości i bez jawnego konfliktu wersji. Niejednoznaczne (`ambiguous`), nieadnotowane (`annotation_missing`), tylko FASTA (`fasta_only`), tylko GTF (`gtf_only`) i `qc_failed` są wydzielone, jeśli występują. Grupa z danymi tylko jednego typu nie tworzy sztucznego drugiego pliku. Zachowujemy oryginalne nagłówki FASTA, ID GTF, wszystkie typy rekordów przypisanych transkryptowi i odpowiadające rekordy gene, jeśli są w wejściu. GTF jest ponownie serializowany przez rtracklayer; formatowanie i kolejność atrybutów mogą ulec zmianie. Oryginał zachowaj.

Raporty: `reference_classification.tsv` (pełna unia), `classification_summary.tsv`, `fasta_gtf_coverage.tsv`, `id_mode_comparison.tsv`, `biotype_dictionary.tsv`, `input_checksums.tsv`, `run_config.R`, `sessionInfo.txt`. Eksport sprawdza ponownie zapisane FASTA oraz ID/biotypy/gene_id GTF. Nie deduplikuje różnych ID o identycznej sekwencji i nie losuje kohort.

**Ważne:** jeżeli przygotowujesz EX, korzystaj z całego oryginalnego REF w Ensembl Calculator lub w Custom GTF. Samo PC+LNC nie jest pełnym zbiorem znanych sekwencji. Jeżeli używasz Custom files, możesz dołączyć pozostałe referencyjne FASTA przez dodatkowe pole ambiguous. Pełny GTF pozostaje potrzebny do kontekstu genomowego. Ekstrakcja nie potwierdza eksperymentalnie funkcji biologicznej, a jedynie standaryzuje etykiety.

## 5. Full i kontrola po analizie

Oprócz dotychczasowych raportów: `stage_timings.tsv` (zmierzone etapy; nie systemowy peak RAM), `missingness_by_source_reason.tsv` (NA według źródła i rozpoznanej przyczyny, reszta oznaczona unresolved), `id_mode_comparison.tsv`, `label_audit.tsv` w Custom z GTF. `learning_curve_plan.tsv` uwzględnia rzeczywistą mniejszą klasę ML_train i progi do 15 000. To plan, nie wyniki uczenia. Full nie wykonuje ponownego splitu; `split_keep`, `split_stage`, `split_tt_set`, `split_role` łączą charakterystykę z podziałem. `gene_overlap.tsv`: w gene-level REF wszystkie sześć par powinno mieć 0 wspólnych genów. `subset_validation.tsv`: wszystkie pary 0 wspólnych ID i dokładnych sekwencji.

Cechy kontekstu PC (np. overlap_pc, genomic_class, dist_to_pc) są opisowe i pozostają w Extended Candidates, nie w Core. Niezależny benchmark wymaga kontroli leakage, podobieństwa/homologii, poprawności etykiet, przetwarzania braków na zbiorze treningowym i rozdzielenia walidacji od testu. Splicing liczy wystąpienia, nie unikalne introny.

## 6. Przykład myszy GRCm39 / Ensembl 115

`prepare_dataset_v4.2_split_only.R` i `prepare_dataset_v4.2_mouse115_full.R` są wygenerowane dla klasycznego cDNA+ncRNA, EX `super_transcriptome.fa` + `super_merged.gtf`, Strict, ścieżka A1, seed 123, CP 0.4, train CP 0.8, train ML 0.75, limity 10000/20000, podział transkryptowy, trzy pliki eksportu. Full używa Biostrings i tsv.gz. Oba mają `preflight_only <- TRUE`. Są to ustawienia przykładowe, nie nowe obliczone wyniki. Dopasuj ścieżki i wybierz nowy out_dir, jeśli uruchamiasz oba warianty.

Wg dostarczonej tabeli liczebności Strict przed deduplikacją i QC: PC 58 697, lncRNA 152 133, pozostałe NC 6 114, ambiguous 58 190 (wśród FASTA), GTF-only 3 262. Rzeczywiste kohorty wyznaczy ponowny preflight. Stare cechy sekwencyjne i strukturalne można w zasadzie ponownie wykorzystać po weryfikacji ID, wejścia i parametrów, ale automatyczne wczytywanie i walidacja starych checkpointów nie są zaimplementowane w tej wersji.

## 7. Testy i ograniczenia

- Biblioteka V4.1 skopiowana identycznie bajtowo. Nowe pomocnicze funkcje są osadzone w wygenerowanych skryptach V4.2; nie nadpisują funkcji rdzenia.
- Chromium: syntetyczny GTF i FASTA gzip; exact 0 / ensembl 4, prawidłowe klasy PC, lncRNA, NC, ambiguous; eksport profilu, jego import do Extractora i obu kalkulatorów; generowanie sześciu wariantów minimal/basic/full, tryb GTF i ręczny w Custom, wybór gene-level i tsv.gz; brak błędów JS w tym teście. To nie jest test wykonania R.
- Brak R/Bioconductor w środowisku przygotowania pakietu. Eksport GTF, gene-level, zmiany QC i Full wymagają pierwszego testu na małym zbiorze w docelowym środowisku, a następnie preflight realnych danych. Nie publikowano na GitHub.
- Inspector liczy ID/długości/wzorce na podstawie lokalnych plików, nie sprawdza identyczności sekwencji przy powtórzonym ID ani tożsamości assembly. Przy dużych GTF zużycie pamięci przeglądarki może być znaczące. Ostateczne QC w R jest obowiązkowe. URL GTF-only może być ograniczony przez CORS; zwykły wieloczłonowy gzip w przeglądarce może wymagać rozpakowania; BGZF jest obsługiwany przez wcześniejszy dekoder.
- Nie wprowadzono natywnego adaptera NCBI GFF3/Parent ani mapowania RefSeq; wymagany jest przygotowany, zweryfikowany GTF z transcript_id i transcript_biotype/transcript_type oraz zgodny FASTA. Nie wprowadzono automatycznego restartu z checkpointów ani klastrowania homologów. Stary rozbudowany manual V4.1 pozostaje obowiązujący dla funkcji rdzenia; ten dokument opisuje różnice V4.2.
