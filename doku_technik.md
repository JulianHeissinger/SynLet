# Technische Entscheidungen, Installation und Aufgabenverteilung

## 1. Technische Entscheidungen

### 1.1 Namensschema
Alle Constraints und Indizes haben sprechende Namen, die mit ihrer Art beginnen.

| Präfix | Art | Beispiel |
|---|---|---|
| `pk_` | Primary Key | `pk_Gene` |
| `fk_` | Foreign Key | `fk_Gene_Organism` |
| `uq_` | Unique | `uq_Gene_Entrez` |
| `ck_` | Check | `ck_SynLet_Diff` |
| `ix_` | Index | `ix_Gene_Tax` |

Ohne eigenen Namen vergibt Oracle einen automatischen wie `SYS_C008123`. Mit dem
Schema ist bei einer Fehlermeldung sofort klar, welche Regel verletzt wurde.

### 1.2 Indizes auf Fremdschlüsseln
Oracle legt nur für Primary Keys und Unique Constraints automatisch Indizes an. Die
Views verbinden die Tabellen aber über Fremdschlüssel, daher haben wir dafür eigene
Indizes erstellt. Das beschleunigt die Joins, macht das Einfügen aber etwas langsamer.

Bei einem zusammengesetzten Primary Key ist die erste Spalte bereits durch dessen
Index abgedeckt. Nur die zweite Spalte braucht einen eigenen.

### 1.3 Wiederholbares DDL-Skript
Ein einfaches `DROP TABLE` bricht mit `ORA-00942` ab, wenn die Tabelle nicht existiert.
Unser Skript liest deshalb aus `user_tables` und `user_views`, was vorhanden ist, und
löscht nur das. Es läuft dadurch auch in einem leeren Schema.
`CASCADE CONSTRAINTS` macht die Reihenfolge beim Löschen egal.

### 1.4 Reihenfolge beim Befüllen
Zuerst werden die Tabellen befüllt, die von keiner anderen abhängen, danach jene mit
Fremdschlüsseln. Andernfalls käme `ORA-02291` (parent key not found).

### 1.5 Generierte Inserts
Die Datei `synlet_dml.sql` wird von `generate_dml.py` erzeugt und nicht von Hand
bearbeitet. Änderungen erfolgen im Skript. Gleiche Eingabedateien ergeben bei jedem
Lauf dieselbe Ausgabe.

### 1.6 PL/SQL-Package
Die Funktionen und die Prozedur sind im Package `synlet_api` zusammengefasst. Die
Spezifikation zeigt, was man aufrufen kann, der Code steht im Body.

Fehler werden mit `RAISE_APPLICATION_ERROR` in verständliche Meldungen übersetzt:

| Code | Bedeutung |
|---|---|
| -20001 | keine Eingabe |
| -20002 | kein passender Eintrag gefunden |
| -20003 | Eingabe ist nicht eindeutig |

## 2. Installation

Voraussetzung ist ein Oracle-Schema mit Rechten für Tabellen, Views, Typen und
Packages. Die Skripte werden in dieser Reihenfolge ausgeführt:

1. `synlet_ddl.sql` legt Tabellen, Indizes und Views an. **Vorhandene Tabellen mit
   gleichem Namen werden dabei gelöscht.**
2. `synlet_dml.sql` lädt die Daten.
3. `synlet_queries.sql` führt die Abfragen aus und legt das Package an.

Neu erzeugen lässt sich die DML-Datei mit:

```
python3 generate_dml.py
```

## 3. Aufgabenverteilung

| Person | Aufgaben |
|---|---|
| Julian | Rohdaten, erstes ERD und dessen Erweiterung |
| Ryan | erstes DDL und Anpassungen |
| Leon | Überarbeitung von ERD und DDL, Import-Skript, Abfragen, Package |
| Paul | Korrekturen am ERD, Namensschema, Verbesserungen an Skript und Package, technische Doku |
