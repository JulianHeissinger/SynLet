-- =====================================================================
-- SynLet - Queries and PL/SQL API (Oracle)
--
-- Run order:  synlet_ddl.sql  ->  synlet_dml.sql  ->  this file
--
-- Part A  ad hoc queries answering the questions behind the project
-- Part B  a PL/SQL package wrapping the prediction for day to day use
--
-- Genes are addressed by Entrez ID, because only 1 956 of the 19 784
-- loaded human genes carry an official symbol: symbols are only known
-- for genes that appear in the BioGRID file itself.
-- Example gene used throughout: MSH2 (Entrez 4436), a DNA mismatch
-- repair gene that is frequently lost in colorectal cancer.
-- =====================================================================

SET SERVEROUTPUT ON
SET LINESIZE 200
SET PAGESIZE 100


-- =====================================================================
-- PART A - QUERIES
-- =====================================================================

-- ---------------------------------------------------------------------
-- A1  What is actually in the database?
-- ---------------------------------------------------------------------
SELECT 'Organism'             AS table_name, COUNT(*) AS rows_loaded FROM Organism
UNION ALL SELECT 'Gene',                 COUNT(*) FROM Gene
UNION ALL SELECT 'GeneAlias',            COUNT(*) FROM GeneAlias
UNION ALL SELECT 'Publication',          COUNT(*) FROM Publication
UNION ALL SELECT 'GeneEssentiality',     COUNT(*) FROM GeneEssentiality
UNION ALL SELECT 'EssentialityEvidence', COUNT(*) FROM EssentialityEvidence
UNION ALL SELECT 'OmaProtein',           COUNT(*) FROM OmaProtein
UNION ALL SELECT 'Orthology',            COUNT(*) FROM Orthology
UNION ALL SELECT 'SynLetEvidence',       COUNT(*) FROM SynLetEvidence
ORDER BY rows_loaded DESC;


-- ---------------------------------------------------------------------
-- A2  Genes per organism, and how many of them carry a symbol
-- ---------------------------------------------------------------------
SELECT o.name                                           AS organism,
       COUNT(*)                                         AS genes,
       COUNT(g.official_symbol)                         AS with_symbol,
       ROUND(100 * COUNT(g.official_symbol) / COUNT(*), 1) AS pct_named
  FROM Gene g
  JOIN Organism o ON o.tax_id = g.tax_id
 GROUP BY o.name
 ORDER BY genes DESC;


-- ---------------------------------------------------------------------
-- A3  The main result: strongest predicted synthetic lethal pairs
--     in human, ordered by how much evidence supports them.
-- ---------------------------------------------------------------------
SELECT NVL(gi.official_symbol, 'Entrez ' || gi.entrez_id)  AS input_gene,
       NVL(gp.official_symbol, 'Entrez ' || gp.entrez_id)  AS partner_gene,
       p.evidence_count,
       p.organism_count
  FROM PredictedSynLet p
  JOIN Gene gi ON gi.gene_id = p.input_gene_id
  JOIN Gene gp ON gp.gene_id = p.synlet_gene_id
 ORDER BY p.evidence_count DESC, gi.entrez_id, gp.entrez_id
 FETCH FIRST 20 ROWS ONLY;


-- ---------------------------------------------------------------------
-- A3b The same list restricted to pairs where both genes carry a
--     symbol. Useful for presenting results, since 690 of the 808
--     predicted genes cannot be named from the loaded data.
-- ---------------------------------------------------------------------
SELECT gi.official_symbol AS input_gene,
       gp.official_symbol AS partner_gene,
       gi.entrez_id       AS input_entrez,
       gp.entrez_id       AS partner_entrez,
       p.evidence_count
  FROM PredictedSynLet p
  JOIN Gene gi ON gi.gene_id = p.input_gene_id
  JOIN Gene gp ON gp.gene_id = p.synlet_gene_id
 WHERE gi.official_symbol IS NOT NULL
   AND gp.official_symbol IS NOT NULL
 ORDER BY p.evidence_count DESC, gi.official_symbol
 FETCH FIRST 15 ROWS ONLY;


-- ---------------------------------------------------------------------
-- A4  The question a cancer researcher actually asks:
--     "This tumour has lost MSH2 - which gene should I target?"
-- ---------------------------------------------------------------------
SELECT NVL(gp.official_symbol, 'Entrez ' || gp.entrez_id) AS candidate_target,
       gp.entrez_id,
       p.evidence_count,
       e.essentiality
  FROM PredictedSynLet p
  JOIN Gene gi ON gi.gene_id = p.input_gene_id
  JOIN Gene gp ON gp.gene_id = p.synlet_gene_id
  LEFT JOIN GeneEssentiality e ON e.gene_id = gp.gene_id
 WHERE gi.entrez_id = 4436                      -- <<< MSH2, change here
 ORDER BY p.evidence_count DESC, gp.entrez_id;


-- ---------------------------------------------------------------------
-- A5  Why does the database believe that? The full evidence trail
--     for one predicted pair: MSH2 (4436) -> POLD1 (5424).
-- ---------------------------------------------------------------------
SELECT o.name                              AS model_organism,
       NVL(mg.official_symbol, mg.systematic_name) AS model_gene,
       NVL(mp.official_symbol, mp.systematic_name) AS model_partner,
       d.rel_type_in  AS orthology_in,
       d.rel_type_out AS orthology_out,
       s.biogrid_interaction_id,
       p.pubmed_id,
       p.author,
       s.qualifications
  FROM PredictedSynLetDetail d
  JOIN Gene gi ON gi.gene_id = d.input_gene_id
  JOIN Gene gp ON gp.gene_id = d.synlet_gene_id
  JOIN Gene mg ON mg.gene_id = d.model_gene_id
  JOIN Gene mp ON mp.gene_id = d.model_partner_gene_id
  JOIN Organism o ON o.tax_id = d.model_tax_id
  JOIN SynLetEvidence s ON s.biogrid_interaction_id = d.biogrid_interaction_id
  JOIN Publication   p ON p.publication_id = s.publication_id
 WHERE gi.entrez_id = 4436                      -- <<< MSH2
   AND gp.entrez_id = 5424                      -- <<< POLD1
 ORDER BY p.pubmed_id;


-- ---------------------------------------------------------------------
-- A6  Which model organism carries the project?
--     Mouse contributes very little: the BioGRID file holds only a
--     handful of mouse synthetic lethality findings.
-- ---------------------------------------------------------------------
SELECT o.name AS model_organism,
       COUNT(DISTINCT d.biogrid_interaction_id) AS findings_used,
       COUNT(DISTINCT d.input_gene_id)          AS human_genes_reached,
       COUNT(DISTINCT d.input_gene_id || ':' || d.synlet_gene_id) AS predicted_pairs
  FROM PredictedSynLetDetail d
  JOIN Organism o ON o.tax_id = d.model_tax_id
 GROUP BY o.name
 ORDER BY predicted_pairs DESC;


-- ---------------------------------------------------------------------
-- A7  How much does the essentiality filter actually remove?
--     An essential gene kills the cell on its own and is therefore
--     useless as a selective drug target.
-- ---------------------------------------------------------------------
WITH unfiltered AS (
    SELECT DISTINCT human_in.gene_id AS input_gene_id,
                    human_out.gene_id AS synlet_gene_id
      FROM Orthology        o_in
      JOIN OmaProtein       human_in  ON human_in.oma_id     = o_in.oma_id_human
      JOIN OmaProtein       model_in  ON model_in.oma_id     = o_in.oma_id_model
      JOIN SynLetUndirected sl        ON sl.gene_id          = model_in.gene_id
      JOIN OmaProtein       model_out ON model_out.gene_id   = sl.partner_gene_id
      JOIN Orthology        o_out     ON o_out.oma_id_model  = model_out.oma_id
      JOIN OmaProtein       human_out ON human_out.oma_id    = o_out.oma_id_human
     WHERE human_in.gene_id != human_out.gene_id
)
SELECT (SELECT COUNT(*) FROM unfiltered)       AS pairs_before_filter,
       (SELECT COUNT(*) FROM PredictedSynLet)  AS pairs_after_filter,
       (SELECT COUNT(*) FROM unfiltered)
         - (SELECT COUNT(*) FROM PredictedSynLet) AS removed_as_essential
  FROM dual;


-- ---------------------------------------------------------------------
-- A8  Publications that contribute the most findings
-- ---------------------------------------------------------------------
SELECT p.pubmed_id,
       p.author,
       COUNT(*) AS findings,
       SUM(CASE WHEN s.high_throughput = 'Y' THEN 1 ELSE 0 END) AS high_throughput
  FROM SynLetEvidence s
  JOIN Publication p ON p.publication_id = s.publication_id
 GROUP BY p.pubmed_id, p.author
 ORDER BY findings DESC
 FETCH FIRST 10 ROWS ONLY;


-- ---------------------------------------------------------------------
-- A9  Publications used by both data sources - the reason essentiality
--     evidence and synthetic lethality findings share one table.
-- ---------------------------------------------------------------------
SELECT p.pubmed_id,
       p.author,
       (SELECT COUNT(*) FROM SynLetEvidence s
         WHERE s.publication_id = p.publication_id)       AS synlet_findings,
       (SELECT COUNT(*) FROM EssentialityEvidence e
         WHERE e.publication_id = p.publication_id)       AS essentiality_calls
  FROM Publication p
 WHERE EXISTS (SELECT 1 FROM SynLetEvidence s
                WHERE s.publication_id = p.publication_id)
   AND EXISTS (SELECT 1 FROM EssentialityEvidence e
                WHERE e.publication_id = p.publication_id)
 ORDER BY p.pubmed_id;


-- ---------------------------------------------------------------------
-- A10 Hub genes: genes with the most synthetic lethal partners, across
--     all loaded organisms. The yeast hubs drive most predictions; the
--     human hubs come from the 2 264 human findings that are loaded but
--     deliberately not used for prediction (see A13).
-- ---------------------------------------------------------------------
SELECT o.name AS organism,
       NVL(g.official_symbol, g.systematic_name) AS gene,
       g.entrez_id,
       COUNT(DISTINCT u.partner_gene_id) AS partners
  FROM SynLetUndirected u
  JOIN Gene     g ON g.gene_id = u.gene_id
  JOIN Organism o ON o.tax_id  = g.tax_id
 GROUP BY o.name, g.official_symbol, g.systematic_name, g.entrez_id
 ORDER BY partners DESC
 FETCH FIRST 15 ROWS ONLY;


-- ---------------------------------------------------------------------
-- A11 Distribution of orthology relationship types.
--     Only 1:1 orthologs are a clean one to one mapping; m:n pairs
--     make a prediction considerably less reliable.
-- ---------------------------------------------------------------------
SELECT rel_type,
       COUNT(*) AS pairs,
       ROUND(100 * RATIO_TO_REPORT(COUNT(*)) OVER (), 1) AS pct
  FROM Orthology
 GROUP BY rel_type
 ORDER BY pairs DESC;


-- ---------------------------------------------------------------------
-- A12 Data gap worth reporting: predicted genes we cannot name,
--     because a symbol is only known for genes present in BioGRID.
-- ---------------------------------------------------------------------
SELECT COUNT(DISTINCT p.input_gene_id) AS predicted_genes,
       COUNT(DISTINCT CASE WHEN g.official_symbol IS NOT NULL
                           THEN p.input_gene_id END) AS named,
       COUNT(DISTINCT CASE WHEN g.official_symbol IS NULL
                           THEN p.input_gene_id END) AS unnamed
  FROM PredictedSynLet p
  JOIN Gene g ON g.gene_id = p.input_gene_id;


-- ---------------------------------------------------------------------
-- A13 Does the method work? The human findings in BioGRID are never
--     used to build a prediction, so they can serve as a control: a
--     predicted pair that was independently observed in human is a hit.
--     Six pairs qualify, all from the RAS signalling pathway.
-- ---------------------------------------------------------------------
SELECT NVL(gi.official_symbol, 'Entrez ' || gi.entrez_id) AS gene_a,
       NVL(gp.official_symbol, 'Entrez ' || gp.entrez_id) AS gene_b,
       p.evidence_count AS model_organism_evidence
  FROM PredictedSynLet p
  JOIN Gene gi ON gi.gene_id = p.input_gene_id
  JOIN Gene gp ON gp.gene_id = p.synlet_gene_id
 WHERE EXISTS (SELECT 1
                 FROM SynLetUndirected u
                WHERE u.gene_id         = p.input_gene_id
                  AND u.partner_gene_id = p.synlet_gene_id)
 ORDER BY p.evidence_count DESC, gi.entrez_id;


-- =====================================================================
-- PART B - PL/SQL API
--
-- The package wraps the prediction so that it can be called with a
-- gene symbol or an Entrez ID, without writing the join chain again.
-- =====================================================================

CREATE OR REPLACE TYPE t_synlet_row AS OBJECT (
    input_symbol    VARCHAR2(50),
    input_entrez    NUMBER(12),
    partner_symbol  VARCHAR2(50),
    partner_entrez  NUMBER(12),
    evidence_count  NUMBER,
    organism_count  NUMBER
);
/

CREATE OR REPLACE TYPE t_synlet_tab AS TABLE OF t_synlet_row;
/


CREATE OR REPLACE PACKAGE synlet_api AS

    -- Resolves an official symbol or an Entrez ID to the surrogate key.
    FUNCTION gene_id_for (p_gene IN VARCHAR2) RETURN NUMBER;

    -- Predicted synthetic lethal partners of one gene.
    --   SELECT * FROM TABLE(synlet_api.partners_of('4436'));
    FUNCTION partners_of (p_gene          IN VARCHAR2,
                          p_min_evidence  IN NUMBER DEFAULT 1)
        RETURN t_synlet_tab PIPELINED;

    -- Comma separated PubMed IDs backing one predicted pair.
    FUNCTION evidence_for (p_input_gene   IN VARCHAR2,
                           p_partner_gene IN VARCHAR2) RETURN VARCHAR2;

    -- Readable report for one gene, printed with DBMS_OUTPUT.
    PROCEDURE print_report (p_gene     IN VARCHAR2,
                            p_max_rows IN NUMBER DEFAULT 15);

END synlet_api;
/


CREATE OR REPLACE PACKAGE BODY synlet_api AS

    c_human CONSTANT NUMBER := 9606;

    ------------------------------------------------------------------
    FUNCTION gene_id_for (p_gene IN VARCHAR2) RETURN NUMBER IS
        v_gene_id NUMBER;
        v_input   VARCHAR2(100) := TRIM(p_gene);
    BEGIN
        IF v_input IS NULL THEN
            RAISE_APPLICATION_ERROR(-20001, 'No gene given.');
        END IF;

        IF REGEXP_LIKE(v_input, '^[0-9]+$') THEN
            SELECT gene_id INTO v_gene_id
              FROM Gene
             WHERE entrez_id = TO_NUMBER(v_input)
                AND tax_id = c_human;
        ELSE
            SELECT gene_id INTO v_gene_id
              FROM Gene
             WHERE UPPER(official_symbol) = UPPER(v_input)
               AND tax_id = c_human;
        END IF;

        RETURN v_gene_id;
    EXCEPTION
        WHEN NO_DATA_FOUND THEN
            RAISE_APPLICATION_ERROR(-20002,
                'Unknown human gene: ' || p_gene
                || '. Try the Entrez ID; most human genes carry no symbol.');
        WHEN TOO_MANY_ROWS THEN
            RAISE_APPLICATION_ERROR(-20003,
                'Symbol ' || p_gene || ' is not unique, use the Entrez ID.');
    END gene_id_for;

    ------------------------------------------------------------------
    FUNCTION partners_of (p_gene         IN VARCHAR2,
                          p_min_evidence IN NUMBER DEFAULT 1)
        RETURN t_synlet_tab PIPELINED
    IS
        v_gene_id NUMBER := gene_id_for(p_gene);
    BEGIN
        FOR r IN (SELECT gi.official_symbol AS input_symbol,
                         gi.entrez_id       AS input_entrez,
                         gp.official_symbol AS partner_symbol,
                         gp.entrez_id       AS partner_entrez,
                         p.evidence_count,
                         p.organism_count
                    FROM PredictedSynLet p
                    JOIN Gene gi ON gi.gene_id = p.input_gene_id
                    JOIN Gene gp ON gp.gene_id = p.synlet_gene_id
                   WHERE p.input_gene_id  = v_gene_id
                     AND p.evidence_count >= NVL(p_min_evidence, 1)
                   ORDER BY p.evidence_count DESC, gp.entrez_id)
        LOOP
            PIPE ROW (t_synlet_row(r.input_symbol,   r.input_entrez,
                                   r.partner_symbol, r.partner_entrez,
                                   r.evidence_count, r.organism_count));
        END LOOP;
        RETURN;
    END partners_of;

    ------------------------------------------------------------------
    FUNCTION evidence_for (p_input_gene   IN VARCHAR2,
                           p_partner_gene IN VARCHAR2) RETURN VARCHAR2 IS
        v_input   NUMBER := gene_id_for(p_input_gene);
        v_partner NUMBER := gene_id_for(p_partner_gene);
        v_result  VARCHAR2(4000);
    BEGIN
        SELECT LISTAGG(pubmed_id, ', ') WITHIN GROUP (ORDER BY pubmed_id)
          INTO v_result
          FROM (SELECT DISTINCT p.pubmed_id
                  FROM PredictedSynLetDetail d
                  JOIN SynLetEvidence s
                    ON s.biogrid_interaction_id = d.biogrid_interaction_id
                  JOIN Publication p
                    ON p.publication_id = s.publication_id
                 WHERE d.input_gene_id  = v_input
                   AND d.synlet_gene_id = v_partner);

        RETURN NVL(v_result, 'no evidence');
    END evidence_for;

    ------------------------------------------------------------------
    PROCEDURE print_report (p_gene     IN VARCHAR2,
                            p_max_rows IN NUMBER DEFAULT 15) IS
        v_gene_id NUMBER := gene_id_for(p_gene);
        v_label   VARCHAR2(100);
        v_total   NUMBER;
        v_shown   NUMBER := 0;
    BEGIN
        SELECT NVL(official_symbol, 'Entrez ' || entrez_id)
          INTO v_label
          FROM Gene WHERE gene_id = v_gene_id;

        SELECT COUNT(*) INTO v_total
          FROM PredictedSynLet WHERE input_gene_id = v_gene_id;

        DBMS_OUTPUT.PUT_LINE('Predicted synthetic lethal partners of '
                             || v_label);
        DBMS_OUTPUT.PUT_LINE(RPAD('-', 62, '-'));

        IF v_total = 0 THEN
            DBMS_OUTPUT.PUT_LINE('  none - the gene has no usable ortholog, '
                                 || 'or it is marked essential.');
            RETURN;
        END IF;

        DBMS_OUTPUT.PUT_LINE(RPAD('partner', 22) || RPAD('entrez', 10)
                             || RPAD('findings', 10) || 'pubmed');

        FOR r IN (SELECT * FROM TABLE(partners_of(p_gene))) LOOP
            EXIT WHEN v_shown >= p_max_rows;
            DBMS_OUTPUT.PUT_LINE(
                RPAD(NVL(r.partner_symbol, '-'), 22)
                || RPAD(TO_CHAR(r.partner_entrez), 10)
                || RPAD(TO_CHAR(r.evidence_count), 10)
                || SUBSTR(evidence_for(p_gene,
                          TO_CHAR(r.partner_entrez)), 1, 60));
            v_shown := v_shown + 1;
        END LOOP;

        DBMS_OUTPUT.PUT_LINE(RPAD('-', 62, '-'));
        DBMS_OUTPUT.PUT_LINE(v_total || ' partner(s) in total, '
                             || LEAST(v_total, p_max_rows) || ' shown.');
    END print_report;

END synlet_api;
/


-- ---------------------------------------------------------------------
-- Usage examples
-- ---------------------------------------------------------------------

-- All predicted partners of MSH2, as a table:
SELECT * FROM TABLE(synlet_api.partners_of('4436'));

-- Only well supported ones, addressed by symbol:
SELECT * FROM TABLE(synlet_api.partners_of('MSH2', 3));

-- Which publications back MSH2 / POLD1?
SELECT synlet_api.evidence_for('4436', '5424') AS pubmed_ids FROM dual;

-- Printed report:
BEGIN
    synlet_api.print_report('4436');
END;
/
