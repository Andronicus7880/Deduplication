# # Academic Reference Deduplicator

This repository contains a Python-based pipeline to import, clean, merge, and deduplicate bibliographic reference records (RIS files) exported from multiple academic databases (PubMed, Scopus, and Web of Science).

## Project Description
When conducting systematic literature reviews or meta-analyses, researchers typically search across multiple databases. This process yields highly overlapping collections of references. This tool automates the process of loading individual `.ris` export files, merging the metadata, grouping matching records using an intelligent clustering algorithm, and outputting both a complete database mapping and a cleaned dataset of unique records.

---

## Features
- **Multi-Source Support:** Automatically processes `.ris` files exported from **PubMed**, **Scopus**, and **Web of Science (WoS)**.
- **Duplicate Detection & Clustering:** Groups duplicate records under a single unique ID (`cluster_id`) while mapping database presence.
- **Smart Conflict Resolution:** Exports a consolidated list of unique papers where fields such as titles and abstracts are resolved by retaining the longest, most complete text.
- **Database Overlap Reporting:** Generates quick metrics regarding database yields and intersection statistics.

---

## Output Files

1. `all_records_combined.csv`
   - Contains every single record imported across all databases.
   - Includes helper flags: `cluster_id` (grouped duplicates share the same ID), `is_duplicate` (boolean), `copies_of_paper` (how many databases yielded this paper), and `found_in` (string showing database overlap, e.g., `PubMed + Scopus + WoS`).

2. `unique_records.csv`
   - Contains exactly one row per unique academic paper (3,657 unique papers from 5,960 total starting records).
   - Automatically resolves metadata inconsistencies by keeping the longest abstract and journal name, and the first non-blank entry for DOI, PMID, and Author.

---

## Reference Pipeline Statistics

Based on your database exports:
- **Total Raw Records Imported:** 5,960
  - PubMed: 1,010
  - Scopus: 2,300
  - Web of Science: 2,650
- **Unique Papers Retained:** 3,657
- **Duplicates Removed:** 2,303

### Database Overlap Insights:
- **WoS Only:** 1,336 papers
- **Scopus Only:** 727 papers
- **All Three (PubMed + Scopus + WoS):** 723 papers
- **Scopus + WoS:** 584 papers
- **PubMed + Scopus:** 265 papers
- **PubMed Only:** 18 papers
- **PubMed + WoS:** 4 papers

---
