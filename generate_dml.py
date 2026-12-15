#!/usr/bin/env python3
"""
Generate synlet_dml.sql from the raw SynLet source files.

The script documents and performs the whole ETL step:
it reads the three data sources, resolves them onto a common key
(Entrez Gene ID), assigns surrogate keys and writes Oracle INSERT
statements in foreign key safe order.

Usage:
    python3 generate_dml.py [data_dir] [output_file] [--check]

    --check  additionally loads the result into an in-memory SQLite
             database and verifies every constraint and both views.
"""

import csv
import sys
import os
import collections

# Taxa that are loaded. Everything else in the BioGRID file is skipped.
SCOPE = {
    9606:   'Homo sapiens',
    10090:  'Mus musculus',
    559292: 'Saccharomyces cerevisiae (S288c)',
}
HUMAN = 9606

SL_FILE = 'BIOGRID-SYSTEM-Synthetic_Lethality-5.0.263.tab3.txt'
OMA_FILES = [
    ('OMA-Pairs_HUMAN-MOUSE_2026-12-02_072952.csv', 10090),
    ('OMA-Pairs_HUMAN-YEAST_2026-12-02_073015.csv', 559292),
]
ESS_FILE = 'G-HumanEssential.tsv'


# ---------------------------------------------------------------- helpers
def nn(value):
    """BioGRID uses '-' for 'no value'."""
    value = value.strip()
    return None if value in ('-', '') else value


def q(value):
    """Quote a string for Oracle, doubling embedded apostrophes."""
    if value is None:
        return 'NULL'
    value = str(value).replace('\r', ' ').replace('\n', ' ').replace("'", "''")
    return "'" + value + "'"


def num(value):
    return 'NULL' if value is None else str(value)


class Model:
    """Everything that will end up in the database."""

    def __init__(self):
        self.genes = {}        # entrez_id -> record
        self.aliases = set()   # (gene_id, alias_type, alias_value)
        self.pubs = {}         # pubmed_id -> record
        self.essentiality = []  # (gene_id, value)
        self.ess_evidence = set()
        self.oma = {}          # oma_id -> (gene_id, oma_group)
        self.orthology = []    # (human_oma_id, model_oma_id, rel_type)
        self.synlet = []       # evidence rows
        self.stats = collections.Counter()

    def gene(self, entrez_id, tax_id):
        entrez_id = int(entrez_id)
        rec = self.genes.get(entrez_id)
        if rec is None:
            rec = {
                'gene_id': len(self.genes) + 1,
                'entrez_id': entrez_id,
                'tax_id': tax_id,
                'biogrid_id': None,
                'official_symbol': None,
                'systematic_name': None,
            }
            self.genes[entrez_id] = rec
        elif rec['tax_id'] != tax_id:
            raise SystemExit(
                'Entrez %d appears for tax %d and %d'
                % (entrez_id, rec['tax_id'], tax_id))
        return rec

    def publication(self, pubmed_id, author=None):
        pubmed_id = int(pubmed_id)
        rec = self.pubs.get(pubmed_id)
        if rec is None:
            rec = {'publication_id': len(self.pubs) + 1,
                   'pubmed_id': pubmed_id,
                   'author': author}
            self.pubs[pubmed_id] = rec
        elif author and rec['author'] is None:
            rec['author'] = author
        return rec


# ------------------------------------------------------------- extraction
def read_synthetic_lethality(model, path):
    with open(path, newline='') as fh:
        reader = csv.reader(fh, delimiter='\t')
        next(reader)
        for r in reader:
            tax_a, tax_b = int(r[15]), int(r[16])

            # Only the three organisms we decided to model.
            if tax_a not in SCOPE or tax_b not in SCOPE:
                model.stats['sl_out_of_scope'] += 1
                continue

            # A gene cannot be synthetically lethal with itself; these rows
            # describe two alleles of one gene and are rejected by
            # ck_SynLet_Diff.
            if r[1] == r[2]:
                model.stats['sl_self_interaction'] += 1
                continue

            gene_a = model.gene(r[1], tax_a)
            gene_b = model.gene(r[2], tax_b)

            for gene, side in ((gene_a, 0), (gene_b, 1)):
                gene['biogrid_id'] = int(r[3 + side])
                gene['official_symbol'] = nn(r[7 + side])
                gene['systematic_name'] = nn(r[5 + side])
                # Pipe separated lists become one row each (1NF).
                for alias_type, column in (('SYNONYM', 9 + side),
                                           ('SWISS-PROT', 23 + side * 3),
                                           ('TREMBL', 24 + side * 3),
                                           ('REFSEQ', 25 + side * 3)):
                    for value in r[column].split('|'):
                        value = nn(value)
                        if value:
                            model.aliases.add(
                                (gene['gene_id'], alias_type, value))

            pub = model.publication(r[14].split(':')[1], nn(r[13]))
            throughput = r[17]
            model.synlet.append({
                'biogrid_interaction_id': int(r[0]),
                'gene_id_a': gene_a['gene_id'],
                'gene_id_b': gene_b['gene_id'],
                'publication_id': pub['publication_id'],
                'high_throughput': 'Y' if 'High Throughput' in throughput else 'N',
                'low_throughput': 'Y' if 'Low Throughput' in throughput else 'N',
                'score': float(r[18]) if nn(r[18]) else None,
                'qualifications': nn(r[20]),
                'source_database': nn(r[22]),
            })
            model.stats['sl_loaded'] += 1


def read_orthology(model, path, model_tax):
    with open(path, newline='') as fh:
        for row in csv.DictReader(fh):
            oma_group = int(row['OmaGroup']) if row['OmaGroup'] else None
            for oma_key, entrez_key, tax in (
                    ('OMAid_1', 'EntrezGene_1', HUMAN),
                    ('OMAid_2', 'EntrezGene_2', model_tax)):
                oma_id = row[oma_key]
                if oma_id in model.oma:
                    continue
                entrez = row[entrez_key]
                if entrez:
                    gene_id = model.gene(entrez, tax)['gene_id']
                else:
                    # OMA entry without an Entrez mapping: it is kept so the
                    # orthology data stays complete, but it can never take
                    # part in a prediction.
                    gene_id = None
                    model.stats['oma_without_entrez'] += 1
                model.oma[oma_id] = (gene_id, oma_group)
            model.orthology.append(
                (row['OMAid_1'], row['OMAid_2'], row['RelType']))
            model.stats['orthology_pairs'] += 1


def read_essentiality(model, path):
    with open(path, newline='') as fh:
        reader = csv.reader(fh, delimiter='\t')
        next(reader)
        for r in reader:
            gene = model.gene(r[0], HUMAN)
            model.essentiality.append((gene['gene_id'], r[1]))
            # The source stores the supporting PMIDs as a comma separated
            # list; they are resolved against the shared Publication table.
            for ref in sorted({p.strip() for p in r[2].split(',') if p.strip()}):
                pmid = ref.split(':')[1] if ':' in ref else ref
                pub = model.publication(pmid)
                model.ess_evidence.add((gene['gene_id'], pub['publication_id']))
            model.stats['essentiality_rows'] += 1


# ----------------------------------------------------------------- output
def write_dml(model, out_path):
    def table(fh, name, columns, rows):
        fh.write('\nPROMPT Loading %s ...\n' % name)
        collist = ', '.join(columns)
        for values in rows:
            fh.write('INSERT INTO %s (%s) VALUES (%s);\n'
                     % (name, collist, ', '.join(values)))
        fh.write('COMMIT;\n')

    with open(out_path, 'w') as fh:
        fh.write(HEADER % {
            'sl_loaded': model.stats['sl_loaded'],
            'sl_scope': model.stats['sl_out_of_scope'],
            'sl_self': model.stats['sl_self_interaction'],
            'genes': len(model.genes),
            'aliases': len(model.aliases),
            'pubs': len(model.pubs),
            'ess': len(model.essentiality),
            'ess_ev': len(model.ess_evidence),
            'oma': len(model.oma),
            'oma_noent': model.stats['oma_without_entrez'],
            'orth': len(model.orthology),
        })

        table(fh, 'Organism', ('tax_id', 'name'),
              ((num(t), q(n)) for t, n in sorted(SCOPE.items())))

        table(fh, 'Gene',
              ('gene_id', 'entrez_id', 'tax_id', 'biogrid_id',
               'official_symbol', 'systematic_name'),
              ((num(g['gene_id']), num(g['entrez_id']), num(g['tax_id']),
                num(g['biogrid_id']), q(g['official_symbol']),
                q(g['systematic_name']))
               for g in model.genes.values()))

        table(fh, 'GeneAlias', ('gene_id', 'alias_type', 'alias_value'),
              ((num(gid), q(typ), q(val))
               for gid, typ, val in sorted(model.aliases)))

        table(fh, 'Publication', ('publication_id', 'pubmed_id', 'author'),
              ((num(p['publication_id']), num(p['pubmed_id']), q(p['author']))
               for p in model.pubs.values()))

        table(fh, 'GeneEssentiality', ('gene_id', 'essentiality'),
              ((num(gid), q(val)) for gid, val in model.essentiality))

        table(fh, 'EssentialityEvidence', ('gene_id', 'publication_id'),
              ((num(gid), num(pid))
               for gid, pid in sorted(model.ess_evidence)))

        table(fh, 'OmaProtein', ('oma_id', 'gene_id', 'oma_group'),
              ((q(oid), num(gid), num(grp))
               for oid, (gid, grp) in model.oma.items()))

        table(fh, 'Orthology', ('oma_id_human', 'oma_id_model', 'rel_type'),
              ((q(h), q(m), q(rel)) for h, m, rel in model.orthology))

        table(fh, 'SynLetEvidence',
              ('biogrid_interaction_id', 'gene_id_a', 'gene_id_b',
               'publication_id', 'high_throughput', 'low_throughput',
               'score', 'qualifications', 'source_database'),
              ((num(s['biogrid_interaction_id']), num(s['gene_id_a']),
                num(s['gene_id_b']), num(s['publication_id']),
                q(s['high_throughput']), q(s['low_throughput']),
                ('NULL' if s['score'] is None
                 else repr(s['score']).upper()),
                q(s['qualifications']), q(s['source_database']))
               for s in model.synlet))

        fh.write("""
PROMPT
PROMPT Load finished.
PROMPT
""")


HEADER = """-- =====================================================================
-- SynLet - DML (Oracle)
--
-- GENERATED FILE - do not edit by hand.
-- Produced by generate_dml.py from the original source files.
-- Run synlet_ddl.sql first.
--
-- Loading decisions taken by the generator:
--   * Only Homo sapiens (9606), Mus musculus (10090) and Saccharomyces
--     cerevisiae (559292) are loaded. %(sl_scope)d BioGRID findings
--     involving other organisms are skipped.
--   * %(sl_self)d findings where interactor A equals interactor B are
--     skipped; a gene cannot be synthetically lethal with itself.
--   * Pipe separated accession and synonym lists are split into
--     GeneAlias, one value per row.
--   * The combined "Throughput" column is split into two flags.
--   * PubMed references from both sources share one Publication table.
--   * Surrogate keys are assigned by the generator so that the file can
--     be loaded in one pass without lookups.
--
-- Rows written:
--   Organism                3
--   Gene                    %(genes)6d
--   GeneAlias               %(aliases)6d
--   Publication             %(pubs)6d
--   GeneEssentiality        %(ess)6d
--   EssentialityEvidence    %(ess_ev)6d
--   OmaProtein              %(oma)6d   (%(oma_noent)d without Entrez mapping)
--   Orthology               %(orth)6d
--   SynLetEvidence          %(sl_loaded)6d
-- =====================================================================

-- Qualification texts contain '&', which SQL*Plus would otherwise read
-- as a substitution variable.
SET DEFINE OFF
SET FEEDBACK OFF
WHENEVER SQLERROR EXIT SQL.SQLCODE ROLLBACK
"""


# ------------------------------------------------------------- validation
def check_with_sqlite(model, ddl_path):
    """Load the model into SQLite and verify constraints and views."""
    import sqlite3

    db = sqlite3.connect(':memory:')
    db.execute('PRAGMA foreign_keys = ON')
    db.executescript(SQLITE_SCHEMA)

    db.executemany('INSERT INTO Organism VALUES (?,?)', sorted(SCOPE.items()))
    db.executemany(
        'INSERT INTO Gene VALUES (?,?,?,?,?,?)',
        [(g['gene_id'], g['entrez_id'], g['tax_id'], g['biogrid_id'],
          g['official_symbol'], g['systematic_name'])
         for g in model.genes.values()])
    db.executemany('INSERT INTO GeneAlias VALUES (?,?,?)', sorted(model.aliases))
    db.executemany(
        'INSERT INTO Publication VALUES (?,?,?)',
        [(p['publication_id'], p['pubmed_id'], p['author'])
         for p in model.pubs.values()])
    db.executemany('INSERT INTO GeneEssentiality VALUES (?,?)', model.essentiality)
    db.executemany('INSERT INTO EssentialityEvidence VALUES (?,?)',
                   sorted(model.ess_evidence))
    db.executemany('INSERT INTO OmaProtein VALUES (?,?,?)',
                   [(k, v[0], v[1]) for k, v in model.oma.items()])
    db.executemany('INSERT INTO Orthology VALUES (?,?,?)', model.orthology)
    db.executemany(
        'INSERT INTO SynLetEvidence VALUES (?,?,?,?,?,?,?,?,?)',
        [(s['biogrid_interaction_id'], s['gene_id_a'], s['gene_id_b'],
          s['publication_id'], s['high_throughput'], s['low_throughput'],
          s['score'], s['qualifications'], s['source_database'])
         for s in model.synlet])
    db.commit()

    violations = db.execute('PRAGMA foreign_key_check').fetchall()
    print('  foreign key violations :', len(violations))

    db.executescript(SQLITE_VIEWS)
    for label, sql in (
            ('PredictedSynLetDetail rows', 'SELECT COUNT(*) FROM PredictedSynLetDetail'),
            ('PredictedSynLet pairs    ', 'SELECT COUNT(*) FROM PredictedSynLet'),
            ('distinct input genes     ', 'SELECT COUNT(DISTINCT input_gene_id) FROM PredictedSynLet'),
            ('pairs with 2 organisms   ', 'SELECT COUNT(*) FROM PredictedSynLet WHERE organism_count = 2')):
        print('  %s:' % label, db.execute(sql).fetchone()[0])

    print('\n  longest values vs. column limits:')
    for label, sql, limit in (
            ('GeneAlias.alias_value', 'SELECT MAX(LENGTH(alias_value)) FROM GeneAlias', 150),
            ('SynLetEvidence.qualifications',
             'SELECT MAX(LENGTH(qualifications)) FROM SynLetEvidence', 1000),
            ('Publication.author', 'SELECT MAX(LENGTH(author)) FROM Publication', 200),
            ('Gene.official_symbol', 'SELECT MAX(LENGTH(official_symbol)) FROM Gene', 50),
            ('Gene.systematic_name', 'SELECT MAX(LENGTH(systematic_name)) FROM Gene', 50),
            ('Organism.name', 'SELECT MAX(LENGTH(name)) FROM Organism', 100),
            ('OmaProtein.oma_id', 'SELECT MAX(LENGTH(oma_id)) FROM OmaProtein', 20)):
        value = db.execute(sql).fetchone()[0] or 0
        flag = 'OK ' if value <= limit else 'TOO LONG'
        print('    %-32s %4d / %4d  %s' % (label, value, limit, flag))

    print('\n  top predictions:')
    for row in db.execute("""
            SELECT COALESCE(gi.official_symbol, 'entrez ' || gi.entrez_id),
                   COALESCE(go_.official_symbol, 'entrez ' || go_.entrez_id),
                   p.evidence_count, p.organism_count
              FROM PredictedSynLet p
              JOIN Gene gi  ON gi.gene_id  = p.input_gene_id
              JOIN Gene go_ ON go_.gene_id = p.synlet_gene_id
             ORDER BY p.evidence_count DESC, gi.entrez_id, go_.entrez_id
             LIMIT 5"""):
        print('    %-22s -> %-22s %3d findings, %d organism(s)' % row)

    print('\n  predictions per model organism:')
    for row in db.execute("""
            SELECT o.name, COUNT(DISTINCT d.input_gene_id || ':' || d.synlet_gene_id)
              FROM PredictedSynLetDetail d
              JOIN Organism o ON o.tax_id = d.model_tax_id
             GROUP BY o.name ORDER BY 2 DESC"""):
        print('    %-34s %d pairs' % row)


SQLITE_SCHEMA = """
CREATE TABLE Organism (tax_id INTEGER PRIMARY KEY, name TEXT NOT NULL UNIQUE);
CREATE TABLE Gene (
  gene_id INTEGER PRIMARY KEY, entrez_id INTEGER NOT NULL UNIQUE,
  tax_id INTEGER NOT NULL REFERENCES Organism, biogrid_id INTEGER UNIQUE,
  official_symbol TEXT, systematic_name TEXT);
CREATE TABLE GeneAlias (
  gene_id INTEGER NOT NULL REFERENCES Gene, alias_type TEXT NOT NULL,
  alias_value TEXT NOT NULL, PRIMARY KEY (gene_id, alias_type, alias_value),
  CHECK (alias_type IN ('SWISS-PROT','TREMBL','REFSEQ','SYNONYM')));
CREATE TABLE Publication (
  publication_id INTEGER PRIMARY KEY, pubmed_id INTEGER NOT NULL UNIQUE,
  author TEXT);
CREATE TABLE GeneEssentiality (
  gene_id INTEGER PRIMARY KEY REFERENCES Gene, essentiality TEXT NOT NULL
  CHECK (essentiality IN ('Essential','Non-essential')));
CREATE TABLE EssentialityEvidence (
  gene_id INTEGER NOT NULL REFERENCES GeneEssentiality,
  publication_id INTEGER NOT NULL REFERENCES Publication,
  PRIMARY KEY (gene_id, publication_id));
CREATE TABLE OmaProtein (
  oma_id TEXT PRIMARY KEY, gene_id INTEGER REFERENCES Gene, oma_group INTEGER);
CREATE TABLE Orthology (
  oma_id_human TEXT NOT NULL REFERENCES OmaProtein,
  oma_id_model TEXT NOT NULL REFERENCES OmaProtein,
  rel_type TEXT NOT NULL, PRIMARY KEY (oma_id_human, oma_id_model),
  CHECK (rel_type IN ('1:1','1:n','m:1','m:n')),
  CHECK (oma_id_human != oma_id_model));
CREATE TABLE SynLetEvidence (
  biogrid_interaction_id INTEGER PRIMARY KEY,
  gene_id_a INTEGER NOT NULL REFERENCES Gene,
  gene_id_b INTEGER NOT NULL REFERENCES Gene,
  publication_id INTEGER NOT NULL REFERENCES Publication,
  high_throughput TEXT NOT NULL, low_throughput TEXT NOT NULL,
  score REAL, qualifications TEXT, source_database TEXT,
  CHECK (gene_id_a != gene_id_b),
  CHECK (high_throughput IN ('Y','N')), CHECK (low_throughput IN ('Y','N')),
  CHECK (high_throughput = 'Y' OR low_throughput = 'Y'));
"""

SQLITE_VIEWS = """
CREATE VIEW SynLetUndirected AS
  SELECT biogrid_interaction_id, gene_id_a AS gene_id, gene_id_b AS partner_gene_id
    FROM SynLetEvidence
  UNION ALL
  SELECT biogrid_interaction_id, gene_id_b, gene_id_a FROM SynLetEvidence;

CREATE VIEW PredictedSynLetDetail AS
  SELECT human_in.gene_id AS input_gene_id, human_out.gene_id AS synlet_gene_id,
         model_gene.tax_id AS model_tax_id, model_in.gene_id AS model_gene_id,
         model_out.gene_id AS model_partner_gene_id,
         sl.biogrid_interaction_id AS biogrid_interaction_id,
         o_in.rel_type AS rel_type_in, o_out.rel_type AS rel_type_out
    FROM Orthology o_in
    JOIN OmaProtein human_in   ON human_in.oma_id    = o_in.oma_id_human
    JOIN OmaProtein model_in   ON model_in.oma_id    = o_in.oma_id_model
    JOIN Gene       model_gene ON model_gene.gene_id = model_in.gene_id
    JOIN SynLetUndirected sl   ON sl.gene_id         = model_in.gene_id
    JOIN OmaProtein model_out  ON model_out.gene_id  = sl.partner_gene_id
    JOIN Orthology  o_out      ON o_out.oma_id_model = model_out.oma_id
    JOIN OmaProtein human_out  ON human_out.oma_id   = o_out.oma_id_human
   WHERE human_in.gene_id != human_out.gene_id
     AND NOT EXISTS (SELECT 1 FROM GeneEssentiality e
                      WHERE e.gene_id = human_in.gene_id AND e.essentiality = 'Essential')
     AND NOT EXISTS (SELECT 1 FROM GeneEssentiality e
                      WHERE e.gene_id = human_out.gene_id AND e.essentiality = 'Essential');

CREATE VIEW PredictedSynLet AS
  SELECT input_gene_id, synlet_gene_id,
         COUNT(DISTINCT biogrid_interaction_id) AS evidence_count,
         COUNT(DISTINCT model_tax_id) AS organism_count
    FROM PredictedSynLetDetail
   GROUP BY input_gene_id, synlet_gene_id;
"""


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    data_dir = args[0] if args else os.path.dirname(os.path.abspath(__file__))
    out_path = args[1] if len(args) > 1 else os.path.join(data_dir, 'synlet_dml.sql')

    model = Model()
    print('Reading sources ...')
    read_synthetic_lethality(model, os.path.join(data_dir, SL_FILE))
    for name, tax in OMA_FILES:
        read_orthology(model, os.path.join(data_dir, name), tax)
    read_essentiality(model, os.path.join(data_dir, ESS_FILE))

    for key in sorted(model.stats):
        print('  %-22s %d' % (key, model.stats[key]))

    write_dml(model, out_path)
    total = (3 + len(model.genes) + len(model.aliases) + len(model.pubs)
             + len(model.essentiality) + len(model.ess_evidence)
             + len(model.oma) + len(model.orthology) + len(model.synlet))
    print('\nWrote %s (%d rows, %.1f MB)'
          % (out_path, total, os.path.getsize(out_path) / 1024 / 1024))

    if '--check' in sys.argv:
        print('\nVerifying in SQLite ...')
        check_with_sqlite(model, os.path.join(data_dir, 'synlet_ddl.sql'))


if __name__ == '__main__':
    main()
