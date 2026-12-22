-- 0031_predicted_gene_layer.sql: a gene layer predicted from the bases, for records whose provider annotates none (2026-12-22, the
-- author's decision after the --orf-finding and --kozak-scan checks; results/README.md §2). The genes come from GenePrediction: every ORF
-- of >= 50 aa read from its first in-frame ATG to its stop, longest first with buried ones dropped. Measured only on eukaryote-infecting
-- RNA viruses, whose genome is itself the mRNA, so Ingest writes it only for those families; bacteria, archaea and phages are not in scope.
--
-- A predicted layer is marked by gene_name.source = 'predicted'. Its genes carry no name (every entry 0) and no protein family, so they
-- are already left out of the protein null, which skips genes without a family, and of the CVTree signatures' family counts. The
-- neighbour graph reads whole-genome profile levels, not genes, so it is unaffected. Nothing else needs to change: readers that must tell
-- a predicted layer from a curated one join gene_name and look at source.

alter table gene_name drop constraint gene_name_source_check;
alter table gene_name add constraint gene_name_source_check check (source in ('bvbrc', 'ncbi', 'upload', 'predicted'));
