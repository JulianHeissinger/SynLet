# Projektdokumentation SynLet

> Gerüst: Jede Frage in 1-2 Sätzen beantworten, danach die Frage löschen.

## 1. Einleitung
- Was war die Aufgabe? (Angabe, Folie "Task")
- Für wen ist die Datenbank gedacht?
- Was kann man am Ende damit abfragen?

## 2. Datenquellen
(Angabe, Folie "Data sources")

| Datei | Herkunft | Wofür verwenden wir sie? |
|---|---|---|
| | | |
| | | |
| | | |

- Welche mitgelieferten Dateien verwenden wir nicht, und warum?

## 3. Datenmodell
- ERD als Bild einfügen (aus `synlet_erd.puml` exportieren)

| Tabelle | Eine Zeile bedeutet ... |
|---|---|
| Organism | |
| Gene | |
| GeneAlias | |
| Publication | |
| SynLetEvidence | |
| OmaProtein | |
| Orthology | |
| GeneEssentiality | |
| EssentialityEvidence | |

- Warum hat `Gene` eine eigene `gene_id`?
- Warum ist `OmaProtein` eine eigene Tabelle?
- Warum ist `PredictedSynLet` eine View und keine Tabelle?

## 4. Annahmen
(Hilfe: Notiz "Assumptions" im ERD)
- Über welche ID verbinden wir die Dateien?
- Welche Organismen laden wir?
- Was passiert, wenn zu einem Gen eine Angabe fehlt?

## 5. Import
- Wie viele Zeilen wurden pro Tabelle geladen? (steht am Anfang von `synlet_dml.sql`)
- Welche Zeilen wurden nicht geladen, und warum? (steht ebenfalls dort)

## 6. Abfragen und Ergebnisse
- 2-3 Abfragen aus `synlet_queries.sql` aussuchen
- Pro Abfrage: Welche Frage beantwortet sie? Screenshot vom Ergebnis in Oracle

## 7. Grenzen
- Wie sicher sind die Ergebnisse?
- Welche Daten fehlen uns?

## 8. Technische Entscheidungen, Installation, Aufgabenverteilung
Siehe `doku_technik.md`
