# Research papers for this project - what to read and where to get it

> **Verify before citing.** These are well-known papers I am confident exist, but I compiled the list from memory and could not
> check each one online. Look every entry up on DBLP (dblp.org) or Google Scholar and copy the BibTeX from there,
> so volume/page numbers are exact.

## Where to find / download papers legally

| Source | Good for | Notes |
|---|---|---|
| **dblp.org** | exact citation + BibTeX for every database paper | search the title; links to publisher and free copies |
| **Google Scholar** (scholar.google.com) | "All versions" link often shows a free PDF | also use "Cited by" to find newer work |
| **PVLDB / vldb.org/pvldb** | all VLDB-journal papers are open access | e.g. TileDB, Morsel-driven (VLDB-affiliated venues) |
| **ACM Digital Library** (dl.acm.org) | SIGMOD, TODS, Computing Surveys | free via most university proxies; many authors host PDFs |
| **arXiv** (arxiv.org) | LSM survey, learned indexes, many preprints | search by title |
| **PubMed / PubMed Central** (ncbi.nlm.nih.gov/pmc) | bioinformatics papers (VCF, Tabix, GEMINI, ClinVar...) | most are free full text |
| **Semantic Scholar** | citation graph, "related papers" | useful for snowballing |
| Author home pages (e.g. db.in.tum.de for Leis/Neumann, stratos.seas.harvard.edu for Idreos) | free PDFs | |

**Search keywords** that work well: `LSM-tree survey`, `skew handling parallel database`, `morsel-driven parallelism`,
`multi-dimensional index genomic`, `variant database indexing`, `bitmap index compression`, `access path selection`.

---

## 1. Core index structures (the baselines)

1. R. Bayer, E. McCreight. *Organization and Maintenance of Large Ordered Indexes.* Acta Informatica 1(3), 1972. - the original B-tree.
2. D. Comer. *The Ubiquitous B-Tree.* ACM Computing Surveys 11(2), 1979. - B+ tree explained; best first read.
3. G. Graefe. *Modern B-Tree Techniques.* Foundations and Trends in Databases 3(4), 2011. - the practical reference (page layout, bulk load, concurrency).
4. P. Lehman, S. B. Yao. *Efficient Locking for Concurrent Operations on B-Trees.* ACM TODS 6(4), 1981. - concurrent B+ trees (relevant if you extend this project to concurrent writes).
5. P. O'Neil, E. Cheng, D. Gawlick, E. O'Neil. *The Log-Structured Merge-Tree (LSM-Tree).* Acta Informatica 33(4), 1996. - the LSM paper.
6. C. Luo, M. J. Carey. *LSM-based Storage Techniques: A Survey.* The VLDB Journal 29, 2020 (arXiv 1812.07527). - read this for compaction policies, Bloom filters, read amplification.
7. N. Dayan, M. Athanassoulis, S. Idreos. *Monkey: Optimal Navigable Key-Value Store.* SIGMOD 2017. - Bloom-filter memory allocation across LSM levels.
8. F. Chang et al. *Bigtable: A Distributed Storage System for Structured Data.* OSDI 2006 (ACM TOCS 26(2), 2008). - industrial LSM design.

## 2. Parallel databases, data skew, scheduling (the research focus)

9. D. DeWitt, J. Gray. *Parallel Database Systems: The Future of High Performance Database Systems.* CACM 35(6), 1992. - shared-nothing partitioning, speed-up and scale-up definitions.
10. C. B. Walton, A. G. Dale, R. M. Jenevein. *A Taxonomy and Performance Model of Data Skew Effects in Parallel Joins.* VLDB 1991. - classifies skew types; vocabulary for your report.
11. D. DeWitt, J. Naughton, D. Schneider, S. Seshadri. *Practical Skew Handling in Parallel Joins.* VLDB 1992. - splitting heavy values across nodes (the same idea as splitting a mega-gene into position ranges).
12. V. Leis, P. Boncz, A. Kemper, T. Neumann. *Morsel-Driven Parallelism: A NUMA-Aware Query Evaluation Framework for the Many-Core Age.* SIGMOD 2014. - dynamic task scheduling over small work units (what `ThreadPool::parallel_for` imitates).
13. R. L. Graham. *Bounds on Multiprocessing Timing Anomalies.* SIAM Journal on Applied Mathematics 17(2), 1969. - the greedy / LPT scheduling bound used to justify the bin-packing step.
14. J. Gray, P. Sundaresan, S. Englert, K. Baclawski, P. Weinberger. *Quickly Generating Billion-Record Synthetic Databases.* SIGMOD 1994. - Zipf data generation for skew experiments.

## 3. Multi-attribute / multi-dimensional access

15. P. G. Selinger et al. *Access Path Selection in a Relational Database Management System.* SIGMOD 1979. - cost-based choice among access paths (what `Partition::execute` does per partition).
16. V. Gaede, O. Günther. *Multidimensional Access Methods.* ACM Computing Surveys 30(2), 1998. - survey of k-d trees, R-trees, grid files, z-order.
17. J. L. Bentley. *Multidimensional Binary Search Trees Used for Associative Searching.* CACM 18(9), 1975. - k-d tree.
18. A. Guttman. *R-Trees: A Dynamic Index Structure for Spatial Searching.* SIGMOD 1984.
19. J. Chambi, D. Lemire, O. Kaser, R. Godin. *Better Bitmap Performance with Roaring Bitmaps.* Software: Practice and Experience 46(5), 2016. - compressed bitmaps, a natural upgrade for the posting lists.
20. K. Wu, E. Otoo, A. Shoshani. *Optimizing Bitmap Indices with Efficient Compression.* ACM TODS 31(1), 2006. - WAH bitmap compression.

## 4. Main-memory and concurrent index research

21. V. Leis, A. Kemper, T. Neumann. *The Adaptive Radix Tree: ARTful Indexing for Main-Memory Databases.* ICDE 2013. - string-key index; a strong alternative for gene-symbol keys.
22. Y. Mao, E. Kohler, R. Morris. *Cache Craftiness for Fast Multicore Key-Value Storage (Masstree).* EuroSys 2012.
23. J. Levandoski, D. Lomet, S. Sengupta. *The Bw-Tree: A B-tree for New Hardware Platforms.* ICDE 2013. - latch-free B-tree.
24. T. Kraska, A. Beutel, E. Chi, J. Dean, N. Polyzotis. *The Case for Learned Index Structures.* SIGMOD 2018. - "future work" direction: a learned model of the position distribution inside a gene.

## 5. Genomics data formats, tools and databases (the medical side)

25. P. Danecek et al. *The Variant Call Format and VCFtools.* Bioinformatics 27(15), 2011. - the VCF paper.
26. H. Li. *Tabix: Fast Retrieval of Sequence Features from Generic TAB-delimited Files.* Bioinformatics 27(5), 2011. - the de-facto region index for VCF (bgzip + binned index); your main "existing practice" reference.
27. P. Danecek et al. *Twelve Years of SAMtools and BCFtools.* GigaScience 10(2), 2021.
28. W. J. Kent et al. *The Human Genome Browser at UCSC.* Genome Research 12(6), 2002. - the genomic **binning** scheme behind many region indexes.
29. U. Paila, B. Chapman, R. Kirchner, A. Quinlan. *GEMINI: Integrative Exploration of Genetic Variation and Genome Annotations.* PLoS Computational Biology 9(7), 2013. - SQL-database approach to VCF querying; direct related work.
30. S. Papadopoulos, K. Datta, S. Madden, T. Mattson. *The TileDB Array Data Storage Manager.* PVLDB 10(4), 2016. - array/LSM-style storage for sparse genomic data.
31. M. Massie et al. *ADAM: Genomics Formats and Processing Patterns for Cloud Scale Computing.* UC Berkeley EECS Tech. Report 2013-207. - columnar, partitioned genomics on Spark.
32. **GenomicsDB** (Broad/Intel; used by GATK `GenomicsDBImport`) - open-source, github.com/GenomicsDB/GenomicsDB. Read the docs and source rather than a paper.
33. Annotation sources: P. Cingolani et al., *SnpEff*, Fly 6(2), 2012; W. McLaren et al., *The Ensembl Variant Effect Predictor*, Genome Biology 17, 2016; M. Landrum et al., *ClinVar*, Nucleic Acids Research 46(D1), 2018; K. Karczewski et al., *gnomAD*, Nature 581, 2020.
34. Real data to benchmark on: 1000 Genomes Project Consortium, *A global reference for human genetic variation*, Nature 526, 2015 (free VCFs at internationalgenome.org); gnomAD (gnomad.broadinstitute.org); ClinVar VCF (ftp.ncbi.nlm.nih.gov/pub/clinvar).

## 6. Benchmarking methodology

35. B. Cooper, A. Silberstein, E. Tam, R. Ramakrishnan, R. Sears. *Benchmarking Cloud Serving Systems with YCSB.* SoCC 2010. - how to define workloads, report latency percentiles and throughput.

---

## Suggested reading order (about one week)
1. Comer (#2) -> LSM survey (#6) -> Tabix (#26): what exists today.
2. Walton et al. (#10) -> DeWitt et al. (#11) -> Morsel-driven (#12): the skew + parallelism argument.
3. Selinger (#15) -> Gaede & Günther (#16): multi-attribute access.
4. GEMINI (#29) and TileDB (#30): closest genomic related work.

## Related-work paragraph skeleton for your report
*Region-indexed flat files (Tabix) answer coordinate queries but not cross-attribute questions; SQL stores such as GEMINI
rely on general-purpose B+ trees; LSM-based array stores (TileDB) optimise ingestion; parallel-database research has
long handled skew by splitting heavy keys across nodes (DeWitt et al.) and by dynamic fine-grained scheduling (Leis et al.).
This project combines position-range splitting of mega-genes, cost-based multi-attribute access paths, and dynamic task
scheduling in one genomic variant index.*
