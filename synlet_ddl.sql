DROP VIEW PredictedSynLet;
DROP TABLE SynLet;
DROP TABLE Orthology;
DROP TABLE Gene;
DROP TABLE Organism;

CREATE TABLE Organism (
    tax_id NUMBER(10) NOT NULL,
    name VARCHAR2(100) NOT NULL,
    CONSTRAINT Organism_PK PRIMARY KEY (tax_id)
);

CREATE TABLE Gene (
    entrez_id NUMBER(12) NOT NULL,
    tax_id NUMBER(10) NOT NULL,
    oma_id VARCHAR2(20),
    official_symbol VARCHAR2(50),
    systematic_name VARCHAR2(50),
    CONSTRAINT Gene_PK PRIMARY KEY (entrez_id),
    CONSTRAINT Gene_Organism FOREIGN KEY (tax_id) REFERENCES Organism(tax_id)
);

CREATE TABLE Orthology (
    human_entrez_id NUMBER(12) NOT NULL,
    model_entrez_id NUMBER(12) NOT NULL,
    rel_type VARCHAR2(5),
    oma_group NUMBER(10),
    CONSTRAINT Orthology_PK PRIMARY KEY (human_entrez_id, model_entrez_id),
    CONSTRAINT Orthology_Human FOREIGN KEY (human_entrez_id) REFERENCES Gene(entrez_id) ON DELETE cascade,
    CONSTRAINT Orthology_Model FOREIGN KEY (model_entrez_id) REFERENCES Gene(entrez_id) ON DELETE cascade
);

CREATE TABLE SynLet (
    biogrid_interaction_id NUMBER(12) NOT NULL,
    entrez_id_a NUMBER(12) NOT NULL,
    entrez_id_b NUMBER(12) NOT NULL,
    throughput VARCHAR2(20),
    pubmed_id NUMBER(10),
    CONSTRAINT SynLet_PK PRIMARY KEY (biogrid_interaction_id),
    CONSTRAINT SynLet_GeneA FOREIGN KEY (entrez_id_a) REFERENCES Gene(entrez_id) ON DELETE cascade,
    CONSTRAINT SynLet_GeneB FOREIGN KEY (entrez_id_b) REFERENCES Gene(entrez_id) ON DELETE cascade,
    CONSTRAINT SynLet_Diff CHECK (entrez_id_a != entrez_id_b)
);

CREATE OR REPLACE VIEW PredictedSynLet AS
    SELECT o1.human_entrez_id AS input_entrez_id,
           o2.human_entrez_id AS synlet_entrez_id,
           s.biogrid_interaction_id
    FROM Orthology o1
    JOIN SynLet s ON s.entrez_id_a = o1.model_entrez_id
    JOIN Orthology o2 ON o2.model_entrez_id = s.entrez_id_b
    UNION
    SELECT o1.human_entrez_id,
           o2.human_entrez_id,
           s.biogrid_interaction_id
    FROM Orthology o1
    JOIN SynLet s ON s.entrez_id_b = o1.model_entrez_id
    JOIN Orthology o2 ON o2.model_entrez_id = s.entrez_id_a;