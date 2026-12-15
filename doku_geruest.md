# Projektdokumentation SynLet

## 1. Einleitung

Aufgabe war es, eine Datenbank zu bauen, die synthetisch letale Genpaare im Menschen
vorhersagt. Dafür werden gemessene Befunde aus Modellorganismen über Orthologie auf
den Menschen übertragen: menschliches Gen -> OMA-Ortholog -> in Maus oder Hefe
gemessener synthetisch letaler Partner -> OMA-Ortholog -> vorhergesagter menschlicher
Partner.

Gedacht ist die Datenbank für die Krebsforschung. Dort sucht man zu einem Gen, das im
Tumor ausgefallen ist, ein zweites Gen, dessen Hemmung nur die Tumorzelle tötet und die
gesunde Zelle verschont.

Abfragen lassen sich am Ende die vorhergesagten Partner zu einem menschlichen Gen, die
Anzahl der Befunde hinter jeder Vorhersage und der vollständige Weg, über den die
Vorhersage zustande kommt. Dazu kommen Auswertungen über den Datenbestand selbst, etwa
welcher Modellorganismus wie viel beiträgt.

## 2. Datenquellen

| Datei | Herkunft | Wofür verwenden wir sie? |
|---|---|---|
| `BIOGRID-SYSTEM-Synthetic_Lethality-5.0.263.tab3.txt` | BioGRID, Release 5.0.263, Datensatz "Synthetic Lethality" | Liefert die gemessenen synthetisch letalen Befunde samt Genen, Aliasnamen und Publikationen. Daraus entstehen `SynLetEvidence`, `Gene`, `GeneAlias` und `Publication`. |
| `OMA-Pairs_HUMAN-MOUSE_2026-12-02_072952.csv` | OMA Browser, Export vom 02.12.2026 | Liefert die Orthologie zwischen Mensch und Maus. Daraus entstehen `OmaProtein` und `Orthology`. |
| `OMA-Pairs_HUMAN-YEAST_2026-12-02_073015.csv` | OMA Browser, Export vom 02.12.2026 | Liefert die Orthologie zwischen Mensch und Hefe, ebenfalls für `OmaProtein` und `Orthology`. |
| `G-HumanEssential.tsv` | mit der Angabe mitgelieferte Essentialitätsliste (Spalten `Gene ID`, `Essentiality`, `Data Source`) | Liefert, ob ein menschliches Gen essentiell ist. Daraus entstehen `GeneEssentiality` und `EssentialityEvidence`. Essentielle Gene werden aus den Vorhersagen ausgeschlossen. |

Die drei Dateien `BIOGRID-ORGANISM-Homo_sapiens-4.4.225.mitab.txt`,
`BIOGRID-ORGANISM-Mus_musculus-4.4.225.mitab.txt` und
`BIOGRID-ORGANISM-Saccharomyces_cerevisiae_S288c-4.4.225.mitab.txt` verwenden wir
bewusst nicht. Sie enthalten zusammen 1,6 GB an Interaktionen anderer Art, etwa
"physical association" oder "colocalization", die für synthetische Letalität nichts
aussagen. Außerdem stammen sie aus dem älteren Release 4.4.225, während die
Letalitätsdaten aus Release 5.0.263 kommen; eine Mischung der beiden Releases würde die
Daten nur inkonsistent machen.

## 3. Datenmodell

![ERD](erd.png)

Das Bild ist aus `synlet_erd.puml` erzeugt und liegt als `erd.png` neben dieser Datei.

| Tabelle | Eine Zeile bedeutet ... |
|---|---|
| Organism | einen geladenen Organismus, identifiziert über seine NCBI-Taxonomie-ID. |
| Gene | ein Gen eines dieser Organismen, identifiziert über seine Entrez-ID. |
| GeneAlias | einen weiteren Namen oder eine Accession-Nummer eines Gens, je Wert eine Zeile. |
| Publication | eine Veröffentlichung, identifiziert über ihre PubMed-ID. |
| SynLetEvidence | einen einzelnen experimentellen Befund aus BioGRID, nicht ein Genpaar. Dasselbe Paar kann mehrfach vorkommen, wenn es mehrere Publikationen berichten. |
| OmaProtein | einen Protein-Eintrag in OMA, mit der Zuordnung zu einem Gen und zur OMA-Gruppe. |
| Orthology | eine Orthologie-Beziehung zwischen einem menschlichen und einem Modellorganismus-Eintrag, mit dem Beziehungstyp `1:1`, `1:n`, `m:1` oder `m:n`. |
| GeneEssentiality | die Einstufung eines Gens als `Essential` oder `Non-essential`. |
| EssentialityEvidence | eine Publikation, die diese Einstufung stützt. |

`Gene` hat eine eigene `gene_id`, weil die Tabelle von vier anderen Tabellen
referenziert wird und ein kurzer Surrogatschlüssel die Joins schlanker hält als die bis
zu zwölfstellige Entrez-ID. Die Entrez-ID bleibt als `uq_Gene_Entrez` eindeutig und dient
weiterhin als fachlicher Schlüssel beim Import.

`OmaProtein` ist eine eigene Tabelle, weil eine Entrez-ID mehrere OMA-Einträge haben
kann (213 Fälle). Die Spalte `oma_group` gehört damit zum OMA-Eintrag und nicht zum Gen.
Außerdem gibt es 2629 OMA-Einträge ohne Entrez-Zuordnung, die in `Gene` keinen Platz
hätten; bei ihnen ist `gene_id` NULL.

`PredictedSynLet` ist eine View und keine Tabelle, weil die Vorhersagen vollständig aus
den geladenen Daten abgeleitet sind. Sie enthalten keine eigene Information und wären
als Tabelle redundant. Ändern sich die Quelldaten oder der Essentialitätsfilter, ist die
View ohne weiteres Zutun aktuell.

## 4. Annahmen

Alle Dateien werden über die Entrez Gene ID verbunden. Sie ist der einzige Schlüssel,
den BioGRID, OMA und die Essentialitätsliste gemeinsam führen.

Geladen werden drei Organismen: Homo sapiens (9606), Mus musculus (10090) und
Saccharomyces cerevisiae S288c (559292). Weiters nehmen wir an, dass in `Orthology` die
erste Spalte den menschlichen Eintrag enthält. Das lässt sich in der Datenbank nicht
erzwingen und wird daher beim Import sichergestellt. Das Versuchssystem ist in der
gesamten Quelldatei konstant ("Synthetic Lethality", genetisch) und wird deshalb nicht
gespeichert.

Fehlt zu einem Gen eine Angabe, bleibt das Feld NULL und die Zeile wird trotzdem
geladen. Betroffen sind vor allem das offizielle Symbol, der systematische Name und der
Score. Fehlt die Essentialität, gilt das Gen nicht als essentiell und wird vom Filter in
`PredictedSynLetDetail` nicht entfernt. Auch die Annahme, dass beide Interaktoren eines
Befundes zum selben Organismus gehören, trifft nicht immer zu (14 Zeilen), weshalb wir
dazu keine Einschränkung festlegen.

## 5. Import

| Tabelle | Geladene Zeilen |
|---|---|
| Organism | 3 |
| Gene | 40867 |
| GeneAlias | 29346 |
| Publication | 2338 |
| GeneEssentiality | 18528 |
| EssentialityEvidence | 56338 |
| OmaProtein | 38172 (davon 2629 ohne Entrez-Zuordnung) |
| Orthology | 25416 |
| SynLetEvidence | 20077 |

Nicht geladen wurden 1687 BioGRID-Befunde, die Organismen außerhalb der drei geladenen
betreffen, sowie 7 Befunde, bei denen Interaktor A und Interaktor B dasselbe Gen sind.
Ein Gen kann mit sich selbst nicht synthetisch letal sein; `ck_SynLet_Diff` würde solche
Zeilen ohnehin ablehnen.

Die Essentialitätsdatei liefert 1511 essentielle und 17017 nicht essentielle Gene. Sie
deckt nur den Menschen ab, für Maus- und Hefegene gibt es daher keine
Essentialitätsangabe.

## 6. Abfragen und Ergebnisse

### A4 - Welches Gen soll man hemmen, wenn MSH2 ausgefallen ist?

Die Abfrage liefert zu einem menschlichen Gen alle vorhergesagten Partner, sortiert nach
der Anzahl der stützenden Befunde. Für MSH2 (Entrez 4436) steht POLD1 (Entrez 5424) mit
5 stützenden Befunden in der Liste. Den vollständigen Nachweispfad dazu zeigt Abfrage A5.

Ergebnis in Oracle:

```
CANDIDATE_TARGET      ENTREZ_ID EVIDENCE_COUNT ESSENTIALITY
-------------------- ---------- -------------- --------------
POLD1                      5424              5 Non-essential

1 row selected.
```

### A6 - Welcher Modellorganismus trägt das Projekt?

Die Abfrage zählt pro Modellorganismus die daraus abgeleiteten Vorhersagen. Die Hefe
liefert 6178 vorhergesagte Paare, die Maus nur 64. Kein einziges Paar wird von beiden
Organismen gestützt, `organism_count` ist immer 1. Der Grund ist die Quelldatei: Sie
enthält nur 38 synthetisch letale Befunde aus der Maus.

Ergebnis in Oracle:

```
MODEL_ORGANISM                     FINDINGS_USED HUMAN_GENES_REACHED PREDICTED_PAIRS
---------------------------------- ------------- ------------------- ---------------
Saccharomyces cerevisiae (S288c)            1269                 780            6178
Mus musculus                                  25                  40              64

2 rows selected.
```

### A13 - Funktioniert die Methode überhaupt?

Die menschlichen Befunde aus BioGRID sind zwar geladen, werden für die Vorhersage aber
nie verwendet. Sie dienen daher als Kontrolle: Ein vorhergesagtes Paar, das unabhängig
davon auch im Menschen gemessen wurde, ist ein Treffer. Von den 6242 vorhergesagten
Paaren sind genau 6 auf diese Weise bestätigt.

Ergebnis in Oracle:

```
GENE_A         GENE_B         MODEL_ORGANISM_EVIDENCE
-------------- -------------- -----------------------
NRAS           RCE1                                 1
NRAS           ICMT                                 1
NRAS           SHOC2                                1
SHOC2          NRAS                                 1
RCE1           NRAS                                 1
ICMT           NRAS                                 1

6 rows selected.
```

Alle sechs Treffer betreffen das RAS-Signalweg-Umfeld: Die Methode findet die
synthetische Letalität zwischen `NRAS` und `RCE1`, `ICMT` beziehungsweise `SHOC2`
allein aus Hefedaten wieder, ohne die menschlichen Befunde je zu verwenden.

## 7. Grenzen

Die Ergebnisse sind Hypothesen und kein Befund. Die View `PredictedSynLetDetail` enthält
10204 Wege, die zu 6242 Paaren über 808 verschiedene Eingabegene führen. Von diesen 6242
Paaren bestätigt die Kontrolle in A13 nur 6, also rund ein Promille. Jede einzelne
Vorhersage muss im Labor geprüft werden.

Ein hoher `evidence_count` bedeutet nicht hohe Sicherheit. Die am höchsten gereihten
Vorhersagen betreffen die Entrez-IDs 3303, 3305, 3306 und 3310 (HSPA1A, HSPA1B, HSPA2,
HSPA8). Sie stehen nur deshalb oben, weil sie `m:n`-Orthologe der SSA-Genfamilie der
Hefe sind und daher viele Wege zum selben Paar führen. Der Zähler belohnt große
Genfamilien, nicht biologische Plausibilität.

Getragen wird das Projekt praktisch allein von der Hefe (6178 von 6242 Paaren). Die Maus
wäre der näher verwandte und damit aussagekräftigere Modellorganismus, steuert aber nur
64 Paare bei, weil BioGRID nur 38 Mausbefunde enthält. Eine gegenseitige Bestätigung
durch zwei Organismen ist damit nicht möglich.

Auch die Orthologie ist ein Unsicherheitsfaktor. Nur `1:1`-Beziehungen sind eine saubere
Zuordnung, und das sind 16122 von 22292 Beziehungen zwischen Mensch und Maus, aber nur
1073 von 3124 zwischen Mensch und Hefe. Bei `1:n`, `m:1` und `m:n` ist nicht klar,
welches der beteiligten Gene die Funktion tatsächlich übernimmt.

An Daten fehlt uns vor allem die Essentialität der Modellorganismen. `G-HumanEssential.tsv`
deckt nur den Menschen ab, Maus- und Hefegene durchlaufen also keinen
Essentialitätsfilter. Zweitens fehlen Gensymbole: Nur 1956 der geladenen menschlichen
Gene haben ein offizielles Symbol, weil Symbole nur für Gene bekannt sind, die selbst in
der BioGRID-Datei vorkommen. Gene werden deshalb durchgehend über ihre Entrez-ID
angesprochen. Drittens fehlen Mausdaten in einem Umfang, der für Vorhersagen brauchbar
wäre.

## 8. Technische Entscheidungen, Installation, Aufgabenverteilung
Siehe `doku_technik.md`
