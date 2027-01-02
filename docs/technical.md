# PrimerDesign: note tecniche

Motore clean-room per il design di primer in Rust (edition 2024, MSRV 1.85),
licenza MIT oppure Apache-2.0.

## Stato

7 di 7: librerie, CLI, binding Python e WebAssembly, benchmark e GUI desktop.
La correzione salina è verificata sull'articolo di Owczarzy et al. 2008
(`primerdesign-thermo/tests/owczarzy2008.rs`): l'esempio svolto torna entro
0,05 °C; sulle misure lo scarto medio è 0,61 °C (456 punti della Table 4 con
Mg2+, massimo 2,4) e 0,60 °C (108 punti della Table 1). Sono dati sperimentali:
l'articolo stesso riporta 0,5-0,8 °C. Questo scarto misura solo la correzione
salina, partendo dalla Tm misurata a 1 M: la previsione completa dalla sequenza
ha un errore medio di 1,57 °C (vedi [benchmarks.md](benchmarks.md)). Le Table S1 e S2 del supplemento non sono
incluse.

```sh
cargo test
cargo +nightly fuzz run boulder
cargo clippy --all-targets -- -D warnings
cargo bench -p primerdesign-dp
cargo +nightly miri test -p primerdesign-masker --lib
cargo +nightly miri test -p primerdesign-masker --lib --target s390x-unknown-linux-gnu
```

## Difetti dell'audit coperti

| ID | Copertura |
|----|-----------|
| F04 | Nessuno stato globale; 16 thread concorrenti danno risultati identici |
| F13 | Statistiche deterministiche; ogni vincolo è controllato prima di `ok` (confronto con una forza bruta indipendente) |
| F15 | Filtri in ordine di costo, DP solo per i candidati rimasti |
| F16 | Specificità in-silico per primer (`SpecificityChecker`) |
| F01 | Liste di intervalli contate prima di allocare; 500 introni |
| F09, F22 | `clap` senza abbreviazioni, numeri finiti |
| F17 | Curve di melting clean-room |
| F18 | Nessun `exit` nelle librerie, segnali con `AtomicBool`, codici 0-6 |
| F21 | Ogni formato scrive su un `Write` |
| F02 | Termine di lunghezza in `f64`, tre regimi testati |
| F07 | Mismatch interni e terminali corretti e usati dalla DP |
| F08 | `ZeroIonicStrength`, ingressi e uscite non finiti rifiutati |
| F10 | Errore sotto 2 nt, nearest-neighbor continuo, formula GC solo opt-in |
| F11, F12 | `ThalScratchpad` e `DpalScratchpad` senza BSS statico |
| F20 | Default moderni, DMSO e formammide, preset, IUPAC, due modi di punteggio dei dimeri, folding del templato a finestra |
| F23 | Ingressi immutabili, validazione prima della normalizzazione |

Sono coperti in parte anche F05 e F19
(maschera e SNP) e F14 (coordinate 0-based, `N` contate nel caso peggiore in
`max_poly_x`).

## Programmazione dinamica (`primerdesign-dp`)

- Dimeri, hairpin, bulge, loop interni (Lyngsø 1999) e multiloop. Per filamenti
  fino a 64 nt si provano direttamente le coppie interne, oltre si usa la
  tabella di Lyngsø; i test confrontano le due strade.
- **ΔG in modo reazione:** usa la correzione salina per stack (eq. 5), la stessa
  con cui si scelgono le strutture. **La Tm dei dimeri** usa invece la stessa
  correzione di `DuplexThermo` (vedi «Sali»), quindi per un duplex perfetto
  coincide con quella; `ds` e `dg` con Mg²⁺ no.
- **End3:** un duplex ancorato al 3' non può essere più stabile del migliore
  in modo `Any`; se questo non raggiunge la soglia, la seconda DP si salta.
- **Cosolventi:** DMSO e formammide aggiungono `ΔH·δ/T` al ΔG (approssimazione
  al primo ordine dello spostamento di Tm).
- **Tempi (hairpin, VM condivisa a 4 core):** circa 4,5 µs a 20 nt, 9 µs a
  25 nt, 27 µs a 36 nt. **Il limite di 10 µs è rispettato fino a circa 25 nt,
  non oltre.** Sono misure criterion su una sequenza fissa, quindi ottimistiche:
  su oligo casuali chiamati da Python i tempi sono da due a tre
  volte più alti. Nessuna allocazione a regime (test con `dhat`).
- **Simmetria:** il gate a 1e-12 vale per costruzione, perché `dimer` in modo
  `Any` ordina i due filamenti. La verifica vera della ricorsione è il test
  interno `raw_recursion_is_strand_symmetric` (1e-9).

## Sali

- Con Mg²⁺ libero: Owczarzy (2008), che ha un regime a sé quando il Mg²⁺ è
  poco (vedi sotto).
- Senza Mg²⁺ libero: SantaLucia & Hicks (2004), eq. 5,
  `ΔS = ΔS(1 M) + 0,368 (N−1) ln[monovalenti]`. È il default
  (`MonovalentSalt::SantaLucia`); `--monovalent-salt owczarzy` (o
  `monovalent_salt="owczarzy"` in Python) sceglie l'equazione di Owczarzy 2004.
  Sui 60 punti senza Mg²⁺ di Owczarzy 2008 l'errore medio è 1,09 °C contro 1,84.
  La scelta è stata fatta su quei punti, che vengono da 12 sequenze.
- **Salto a tracce di Mg²⁺:** «senza Mg²⁺ libero» significa meno di 1 µM. Appena
  sopra, finché il Mg²⁺ pesa poco rispetto ai monovalenti, la formula di
  Owczarzy 2008 ricade nell'equazione di Owczarzy 2004. Con 50 mM K⁺ e 0,8 mM
  dNTP, aggiungere una traccia di Mg²⁺ libero *abbassa* la Tm di circa 1,5 °C.
  Vicino al pareggio tra dNTP e Mg²⁺ la Tm va letta con questo margine; con
  `--monovalent-salt owczarzy` il salto non c'è.

## Forcine

Un primer o una sonda si scartano se la forcina ha ΔG37 < −3 kcal/mol (1 M Na⁺,
`min_hairpin_dg`) oppure se è ancora formata (ΔG < 0 ai sali della reazione) alla
temperatura di annealing di progetto, 55 °C con i default. `hairpin_limit` (CLI:
`--max-hairpin-tm`) fissa un'altra temperatura, per esempio i 47 °C di Primer3;
`Off` toglie il limite, solo dalla libreria Rust. Su 3348 coppie qPCR funzionanti
a 60 °C le forcine che fondono tra 47 e 55 °C costano circa un punto di efficienza, differenza non
significativa; altre temperature di annealing non sono state provate.
I tetraloop speciali chiusi da A·T hanno +1,0 kcal/mol: non è nell'articolo, è
calibrato sulle Tm misurate (Ke et al. 2025).
Allo stesso modo, un loop di 4 che inizia e finisce con G·C o C·G ha −1,0 kcal/mol.

## Vincoli dei primer e preset qPCR

- **GC clamp** (`gc_clamp`, `--gc-clamp`, `PRIMER_GC_CLAMP`): basi G/C consecutive
  richieste al 3', 1 di default, 0 lo toglie. Non vale per le sonde.
- **Max poly-X** (`--max-poly-x`): 4 di default (era 5 nella 0.1.0).
- **GC ottimale** (`opt_gc_percent`, `--opt-gc`, `PRIMER_OPT_GC_PERCENT`): 50 % di
  default; ogni punto di distanza aggiunge 0,05 alla penalità (`gc_weight`). Se
  non è indicato e i limiti lo escludono, si sposta sul limite più vicino (riga
  di comando e Boulder).
- **Preset qPCR** (`--qpcr`, spunta nell'app): prodotto 70–150, lunghezza
  18/20/25, Tm 59/60/61 °C, differenza di Tm 1 °C, GC 40/50/60 %, clamp 1, poly-X
  4, K⁺ 50 mM, Mg²⁺ 3 mM, dNTP 0,8 mM e le regole di qualità qui sotto
  (`--no-strict` le toglie). Sono valori di partenza: **Mg²⁺, sali e
  dNTP vanno adattati al master mix**. Le altre opzioni hanno la precedenza.
- **Regole di qualità** (`EngineSettings::quality`, `--strict`; sempre attive
  nell'app, spente di default nella libreria e nei binding):
  - la Tm dei primer (limiti, ΔTm, Ta suggerita, obiettivo |Tm − ottimo|) si
    calcola alle condizioni di Primer-BLAST: Na⁺ 50 mM, Mg²⁺ 1,5 mM, dNTP
    0,6 mM, primer 50 nM, con il Mg²⁺ libero convertito in sale monovalente
    (120·√(Mg²⁺ − dNTP)) e correzione SantaLucia; anche la Tm della sonda, con lo stesso rapporto di
    concentrazione. Le condizioni della reazione restano per le forcine
    e le curve di melting;
  - al massimo 3 G/C nelle ultime cinque basi;
  - complementarità (+1 appaiamento, −1 mismatch, −2 per base in gap) al massimo
    4 in un punto qualsiasi e 2 al 3' per il primer con se stesso, 5 e 2 tra i due
    primer;
  - penalità: 0,5 per ogni G/C oltre 2 nelle ultime cinque, 0,25 per punto di
    self-complementarità oltre 2 e per punto al 3', GC 0,1 per punto
    percentuale (al posto di `gc_weight`).
  I controlli di ΔG di forcine e dimeri restano invariati. L'app, se non trova
  nessuna coppia, prova con 6/3 per la complementarità e 1 °C in più sulla Tm
  (e sulla differenza di Tm), poi, con un genoma, toglie la regola di BLAST, poi
  entrambe, poi un mismatch; un avviso dice cosa.

## Masker (`primerdesign-masker`)

- **Modello:** `P = logistic(-4,336 + 0,1772·ln f11 + 0,239·ln f16)` (Kõressaar
  et al. 2018), soglia 0,1; di default si maschera solo la base 3'. Un k-mer
  assente dalla lista conta 1 (ipotesi nostra).
- **Lista k-mer:** formato proprio (intestazione di 24 byte, record di 12 byte),
  descritto in `records.rs`; si importa da testo `PAROLA CONTEGGIO`. La lettura
  dei `.list` di GenomeTester4 non c'è ancora.
- `open` controlla solo intestazione e dimensione; `verify` controlla i record.
- **File mappati:** troncare una lista aperta termina il processo (SIGBUS);
  `load` la legge in memoria. Su Windows una lista aperta non si può
  sostituire. Il crate non è stato provato su Windows né su macOS.
- **SNP:** la maschera riguarda le ultime N basi al 3'; per il resto del primer
  si usa `SnpSet::overlaps`.
- **Specificità:** `Genome` tiene il riferimento in tre piani di bit (3 bit per
  base, 1,1 GB per hg38) e confronta 1024 posizioni alla volta con contatori
  verticali: ricerca esaustiva sui due filamenti, senza indice. Un sito conta con al
  massimo 1 mismatch nelle ultime 5 basi al 3' e 3 in tutto (fino a 5). Le basi
  ambigue non si appaiano mai; inserzioni e delezioni non sono cercate.
  `write_packed` salva i piani in un file compatto (`.pdg`, 2 bit per base più gli
  intervalli ambigui e un'impronta), che `--reference` accetta come un FASTA.
  L'app scarica da NCBI i genomi umano e di *E. coli* al primo avvio
  (`gui/src-tauri/src/genomes.rs`): ripresa con `Range`, controllo dell'impronta,
  poi file `.pdg` nella cartella dati dell'utente. Servono circa 1,7 GB liberi e
  1,2 GB di memoria durante la conversione.
  `ReferenceScan` resta nella libreria per chi deve tenere conto delle varianti.
- `unsafe` nel workspace: la mappatura dei file in `map.rs` e, in `genome.rs`, la
  chiamata alla scansione compilata per AVX2, dopo averne verificato la presenza.

## Engine (`primerdesign-engine`)

- `Designer::design` usa il pool di thread rayon corrente. Coordinate 0-based.
- **Obiettivo:** distanza del ΔG(Ta) dal ΔG di un primer ideale (ΔH medio delle
  coppie WC sulla lunghezza ottimale, ΔS che dà la Tm ottimale), più il peso
  sulla lunghezza. Con `Objective::Tm` si usa la distanza in °C.
- **Soglie** di hairpin, dimeri, differenza di Tm e pesi: sono scelte nostre,
  modificabili in `EngineSettings`.
- **Sequenze annotate:** il prodotto deve contenere tutti i target e, se ci sono
  introni, almeno uno (il primer non può toccare un introne).
- **Ricerca pigra:** hairpin, self-dimeri, specificità e libreria si calcolano
  solo per i primer delle coppie che vengono raggiunte, dalle penalità più
  basse, a blocchi. La ricerca si ferma quando nessuna coppia non ancora vista
  può entrare nella scelta: il costo minimo delle altre coppie si stima con la
  coppia più economica di ogni fascia di posizioni del 3'. Il test `lazy.rs` confronta le coppie scelte con
  quelle della ricerca esaustiva su configurazioni casuali.
- **Statistiche:** con la ricerca pigra i conteggi degli scarti riguardano solo
  ciò che è stato esaminato (`unchecked` e «not needed» contano il resto).
  `EngineSettings::exhaustive_statistics` rimette il controllo di tutti i
  candidati, più lento. La geometria e la differenza di Tm delle coppie si
  contano sulle combinazioni generate, non su quelle tagliate dal limite di
  penalità.
- **Sonde (`--probe`):** 18–30 nt (ottimo 24), Tm 65–73 °C (ottimo 69), GC
  30–80 %, omopolimeri al massimo di 4, nessuna G al 5', almeno tante C quante
  G. La sonda sta tra i due primer, su uno dei due filamenti, senza hairpin,
  self-dimeri o dimeri con i primer oltre soglia. Una coppia senza sonda viene
  scartata. La penalità della sonda non entra nel punteggio della coppia.
  Le sonde **non** sono controllate contro `--reference` né contro le maschere
  k-mer.
- **Librerie di mispriming (`--mispriming-library`, FASTA):** allineamento
  locale (Smith & Waterman 1981) contro ogni sequenza e il suo complemento
  inverso, con +1 per coppia, −1 mismatch, −2 gap, −0,25 per `N`; si scarta
  sopra `--max-library-score` (12). Si calcolano 32 posizioni della libreria
  insieme, in byte con saturazione; un test confronta il verdetto con
  `DpalScratchpad`. Oligo fino a 63 nt. Il tempo cresce in proporzione alla
  libreria: con librerie di megabasi può dominare.
- **Molte coppie richieste:** se le prime `pool_size` coppie valide non bastano
  per `num_return` coppie distanziate, si aggiungono le successive compatibili
  con quelle già prese (scelta golosa per penalità). Quando la richiesta è
  impossibile (stampo corto, distanze grandi) si scandiscono tutte le coppie, e
  su stampi lunghi questo può richiedere decine di secondi.
- **Scelta top-k:** insieme più grande e poi di costo minimo con estremità 3'
  distanziate. Ha un limite di lavoro: se non dimostra l'ottimo, o il pool pieno
  non basta, `selection_optimal` è `false` (succede spesso con richieste grandi,
  per esempio `num_return = 50`). L'insieme scelto può non contenere
  la coppia singolarmente migliore.
- **Specificità:** con un genoma si scarta la coppia che forma un amplicone non
  voluto entro 4000 bp (F-R, F-F o R-R), il criterio di Ye et al. 2012 (Primer-BLAST,
  doi 10.1186/1471-2105-13-134). Un solo amplicone con entrambi i primer esatti è
  considerato il bersaglio. Un primer con oltre 65 536 siti è scartato.
  Oltre ai siti fino a 4 mismatch contano quelli a 5 che BLAST
  segnala con i parametri di Primer-BLAST: 7 basi esatte di fila e punteggio locale
  almeno S = ceil(ln(1,02·basi/30000)/0,99), ricavato da BLAST+ 2.12 senza errori su
  circa 70 000 siti (S = 12 sul genoma umano, 11 sui trascritti). Nei trascritti sono
  ammesse solo le varianti di un gene, una delle quali esatta e della lunghezza voluta.
  Il default di 4 mismatch è nostro (Ye et al. ne usano fino a 5): in una ricerca
  esaustiva su 3 Gb, 5 mismatch darebbero per caso migliaia di siti per primer.
- **SADDLE:** funzione di badness dell'articolo (Xie et al. 2022); il
  raffreddamento lineare è una scelta nostra.
- **Limiti:** stampo fino a 1 Mb. Il gate di memoria è misurato su 50 kb
  (circa 43 MB di picco).

## Riga di comando (`primerdesign`)

```sh
primerdesign design input.fa --num-return 5            # FASTA, JSON o Boulder-IO
primerdesign design input.fa --reference genoma.fa     # scarta chi amplifica altrove (anche .gz)
primerdesign tm ACGTTGCAAGGCTAACGT --ta 55
primerdesign thal PRIMER1 PRIMER2 --mode end3
primerdesign mask build conteggi.txt --k 11 --out 11.list
primerdesign mask apply template.fa --list11 11.list --list16 16.list
primerdesign melt SEQUENZA --from 70 --to 100 --step 0.5
```

- **Coordinate:** JSON e `--product-size` usano intervalli 0-based con fine
  esclusa. Boulder-IO usa `inizio,lunghezza` e `PRIMER_FIRST_BASE_INDEX`
  (default 0).
- **Boulder-IO:** è un sottoinsieme dei tag di Primer3. Nessun tag passa al
  record successivo (Primer3 invece li conserva); i tag sconosciuti sono
  segnalati in `PRIMER_WARNING`. `SEQUENCE_INTRON_LIST` è un tag nostro.
- **Codici di uscita:** 0 tutto fatto, 1 qualche templato senza coppie, 2 riga
  di comando errata, 3 dati non validi, 4 errore di I/O, 5 errore di calcolo,
  6 interrotto. Con più record vale il peggiore.
- **SIGINT/SIGTERM:** si fermano al primo punto di controllo; un secondo segnale
  chiude subito.
- **Riferimento:** fino a 1 Gb per sequenza; viene scandito per intero per ogni
  primer, quindi va bene per genomi piccoli o singoli cromosomi.
- **Preset e sali:** `--polymerase q5` e `phusion` sostituiscono Mg2+ (Taq, il
  default, usa quello impostato, 1,5 mM se non lo si tocca); se ne è
  stato dato un altro valore compare un avviso.

## Binding

```sh
cd crates/primerdesign-bindings
maturin build --release          # poi pip install del wheel prodotto
python tests/test_python.py
cd ../..
cargo build --release -p primerdesign-bindings --features wasm --target wasm32-unknown-unknown
wasm-bindgen --target nodejs --out-dir pkg target/wasm32-unknown-unknown/release/primerdesign_bindings.wasm
node crates/primerdesign-bindings/tests/test_wasm.cjs pkg/primerdesign_bindings.js
```

```python
import primerdesign
primerdesign.calc_tm("AGCGGATAACAATTTCACAC", mg_mm=2.0)
session = primerdesign.ThermoSession(dmso_pct=5.0)   # immutabile
session.design(template, product_size=(100, 300))["pairs"]
session.calc_hairpin(oligo, reaction_temp=60.0)
```

- Ogni calcolo rilascia il GIL; non c'è stato globale.
- Ogni `design` usa thread propri (funziona anche dopo un `fork`) e si ferma
  con Ctrl-C.
- Hairpin e dimeri, senza `reaction_temp`, sono a 37 °C in 1 M Na+ e ignorano
  la chimica della sessione.
- Il wheel usa la stable ABI (Python 3.9 o successivi).
- `unsafe`: le macro di PyO3 e wasm-bindgen ne generano, quindi questo crate usa
  `deny(unsafe_code)` invece di `forbid`. Nessun `unsafe` è scritto a mano.
- `wasm-bindgen` avvisa che il profilo release toglie la sezione
  `target_features` (`strip = true`); il modulo funziona in Node.

## GUI desktop (`gui/`, Tauri v2)

È un workspace a parte, perché richiede la webview di sistema. Su Ubuntu 24.04:
`apt install libwebkit2gtk-4.1-dev libgtk-3-dev librsvg2-dev`; su Windows basta
WebView2.

```sh
cd gui/src-tauri
cargo test
cargo run --release
```

- A sinistra sequenza, lunghezza del prodotto, polimerasi e pulsante, con
  regione, vincoli e condizioni in gruppi richiudibili; a destra la tabella delle
  coppie e, per quella scelta, le schede Map, Structures e Melting (SVG). Il PDF
  contiene tutto.
- Posizioni contate da 1, estremi inclusi.
- Export CSV (colonne e codici del foglio ordini IDT; il formato Sigma non è
  stato verificato), TSV, FASTA; il PDF si ottiene dalla
  finestra di stampa.
- I calcoli girano fuori dal thread dell'interfaccia; «Stop» ferma il
  design.
- L'interfaccia è in inglese. `.github/workflows/desktop.yml` compila l'app per
  Windows, macOS (universale) e Linux (AppImage), la avvia e disegna primer su
  Windows, macOS e Ubuntu; un branch `release/v*` prepara la release in bozza. Non sono state provate la
  finestra di salvataggio e la stampa.
- Offre sonda qPCR e libreria di mispriming. La sonda entra in TSV, FASTA e
  PDF, non nel CSV d'ordine (servono fluoroforo e quencher). Non crea installer: ogni sistema ha un solo file da aprire.
- Font IBM Plex inclusi (SIL OFL 1.1, `ui/fonts/LICENSE-IBM-Plex.txt`).
- Gruppo «Exon junctions (mRNA)» (`src/exons.rs`): le giunzioni si scrivono a
  mano (`157:801, 390:384`, ultima base dell'esone contata da 1), si leggono da un
  GFF3, GenBank o feature table, oppure si cercano per accession: RefSeq con le
  E-utilities di NCBI (gene, posizione sul cromosoma, feature table), Ensembl con
  `lookup/id`. Esce solo l'accession, mai la sequenza. Almeno 350 ms tra le
  richieste, fino a 3 tentativi se il server è occupato, connessione 10 s, totale
  30 s, risposta al massimo 20 MB; «Stop» interrompe subito e l'ultimo
  trascritto trovato resta in memoria. La sequenza deve essere lunga quanto gli
  esoni (oltre è ammessa solo la coda poli-A). La regola non viene mai allentata
  dai ripieghi dell'app. I test usano un server locale finto.

## Benchmark

```sh
cargo bench -p primerdesign-benchmarks
python benchmarks/validate_primer3.py   # accordo sulla Tm con primer3-py >= 2.4.0
python benchmarks/compare_primer3.py    # precisione, tempi e design a confronto
```

I risultati del confronto sono in [benchmarks.md](benchmarks.md).

### Verifica dei primer con Primer3

`python benchmarks/verify_primer3.py` fa giudicare a Primer3 (dando a Primer3 i due primer,
stessi sali e stessi limiti sui primer) le coppie scelte da PrimerDesign su 300
stampi casuali (30–70 % GC, 500–5000 bp). Su 1500 coppie:

- posizione, filamento, lunghezza del prodotto, lunghezza, GC, omopolimeri, Tm
  e differenza di Tm: nessuna violazione; la Tm differisce al massimo di 0,08 °C;
- self-dimeri e dimeri crociati sotto il limite di Primer3 (47 °C);
- Primer3 accetta 1099 coppie e rifiuta le altre, **tutte per le forcine**: il suo
  limite è 47 °C, il nostro la temperatura di annealing (vedi «Forcine»), e i due
  modelli non danno la stessa Tm. Con il limite a 47 °C ne accetta 1298.
  Sulle coppie pubblicate e funzionanti il limite di Primer3 ne scarta il 40,5 %
  (riso) e il 23,2 % (Medicago): vedi [benchmarks.md](benchmarks.md).

## Curve di melting

Ricorsione di Poland con il fattore di loop scritto come somma di esponenziali
(l'idea di Fixman & Freire 1977). Stack di SantaLucia 2004, loop interno di 6 nt
della stessa fonte scalato con l'eq. 7 (esponente 2,44). **La parametrizzazione
non è stata confrontata con curve sperimentali**: va letta come indicativa.

## Ipotesi di modello

- Solo coppie Watson-Crick: niente eliche G·T, e i 38 tetraloop della Table S1
  chiusi da G·T non vengono usati.
- Estremi di loop complementari o `N`: mismatch contato zero (nelle forcine con
  loop di 4, estremi G·C o C·G: −1,0 kcal/mol, vedi «Forcine»).
- Multiloop lineare (a = 2,4, b = 0,2, c = 0,2), dangling `d2`, nessuno stacking
  coassiale. La forma lineare si discosta dalla Table S2 in alcuni casi (per
  esempio con 3 o 4 eliche senza nucleotidi spaiati).
- Owczarzy usa il numero totale di coppie, come se i loop non interrompessero
  l'elica. I fold usano l'eq. 5. I dangling non hanno termine salino.
- Il termine di simmetria dipende dalla sequenza (palindromo), non dalla
  struttura trovata.
- `End3` richiede solo che la base 3' sia appaiata, non che ci sia stampo oltre.
- `mispriming` su stampi lunghi vede solo i siti con un seed 3' esatto, con 6 nt
  di margine per i bulge.

## Scelte e scostamenti dalla specifica

- **DMSO:** default 0,75 °C/% (von Ahsen et al. 2001, PMID 11673362). Per
  confronti con Primer3 si imposta `dmso_factor = 0,6` (Chester & Marshak 1993,
  PMID 8470801).
- **Equilibrio Mg/dNTP:** la costante `Ka = 3e4 M^-1` viene da Owczarzy 2008.
  La sottrazione lineare (default) è quella di von Ahsen.
- **Concentrazioni asimmetriche:** il termine nel logaritmo è
  `C_primer - C_template/2`, senza dividere per 4.
- **Verifica dei sali:** il confronto con Biopython dà uno scarto massimo di
  0,009 °C; il confronto con le misure di Owczarzy 2008 è descritto sopra.
- **Preset:** cambiano la regola di Ta e, per Q5 e Phusion, il Mg2+ (che
  sostituisce il valore dato); Taq usa quello dato.
  I buffer NEB Q5 e Phusion contengono sali monovalenti e additivi proprietari
  che non sono modellati: **Tm e Ta non coincidono con il calcolatore NEB**.
  La GUI lo dice accanto ai preset.
- **Tris:** non è modellato.
- **Loop speciali:** la tabella di triloop e tetraloop è trascritta dalla
  Table S1 del supplemento di SantaLucia & Hicks (2004), con
  `ΔS = (ΔH - ΔG37) / 310,15`. La penalità A·T di 0,5 kcal/mol vale solo per i
  triloop (eq. 8); per i tetraloop non si aggiunge (eq. 9).
- **F07:** `AC/TC` e `CT/CA` sono lo stesso stack letto dai due filamenti.
