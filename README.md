#  Hadeeul NRM Tools

A fast, lightweight Fortran utility for animal breeding and quantitative genetics that constructs the **Numerator Relationship Matrix ($\mathbf{A}$)** and its **Sparse Inverse ($\mathbf{A}^{-1}$)** from pedigree records using **Henderson’s Rules** (ignoring inbreeding in Mendelian sampling variance).

---

##  Key Features

- **High-Speed Alphanumeric ID Hashing ($O(1)$ Lookup):**
  Implements a custom open-addressing hash table with linear probing (`compute_hash`, `insert_into_hash`, `search_in_hash`) to map complex string-based animal, sire, and dam IDs (up to 40 characters) into sequential integer indices without slow linear searches—enabling rapid processing of massive livestock pedigrees.
- **Scalable Sparse Inverse Construction ($\mathbf{A}^{-1}$):**
  Applies Henderson’s rules directly to generate coordinate-format `(Row, Col, Value)` triplets in double precision (`real(dp)`), sorts them externally via PowerShell, and merges duplicate `(Row, Col)` entries into a clean, deduplicated sparse matrix (`Ainv_final.csv`) ready for Mixed Model Equations (MME) and BLUP evaluations.
- **Adaptive Dense Matrix Generation ($\mathbf{A}$ & $\mathbf{A}^{-1}$):**
  - Automatically computes and exports the full dense Numerator Relationship Matrix with Animal ID headers (`NRM_dense.csv`) when the pedigree contains **$\le 100$ animals**.
  - Prints formatted $\mathbf{A}$ and $\mathbf{A}^{-1}$ matrices directly to the terminal for immediate verification on small datasets (**$\le 20$ animals**).
- **Flexible & Fault-Tolerant CSV Parsing:**
  Safely handles missing parent entries (denoted as `0` or blank fields), skips empty lines automatically, and strips surrounding quotation marks from drag-and-drop file paths in Windows terminals.
- **Cross-Directory Automatic Output:**
  Detects both forward (`/`) and backward (`\`) path separators to automatically save all generated output files in the exact same directory as the input pedigree CSV.

---

##  Performance Benchmark

Tested on a large-scale livestock pedigree dataset to evaluate real-world throughput and memory efficiency on consumer hardware:

- **Dataset Size:** 180,000 animals
- **Total Execution Time:** **182.876 seconds** (~3 minutes 3 seconds, including ID hashing, Henderson triplet generation, external PowerShell sorting, and duplicate merging)
- **Test Environment:**
  - **System:** Personal Laptop
  - **Processor:** AMD Ryzen 5 (7000 Series)
  - **Memory:** 16 GB RAM
  - **OS:** Windows

---

##  Prerequisites

- **Fortran Compiler:** `gfortran` (GCC) or Intel `ifx`/`ifort` supporting Fortran 2008 (`execute_command_line` and `newunit`).
- **Operating System:** Windows (uses PowerShell `Sort-Object` to sort intermediate triplets externally).

---

##  Compilation & Usage

### 1. Compile the Program
Using `gfortran`:
```bash
gfortran -O3 source_code.f95 -o hadeeul_nrm_tools.exe
```

### 2. Run the Executable
```bash
./hadeeul_nrm_tools.exe
```
When prompted, enter the path to your pedigree CSV file (drag-and-drop paths with surrounding quotes are handled automatically):
```text
--- Hadeeul NRM Tools ---
Enter pedigree CSV path:
"C:\data\pedigree.csv"
```

---

##  Input File Format

The input file must be a **CSV file with a header row** and three columns ordered as `Animal,Sire,Dam`.
- Pedigree records **must be sorted chronologically** (parents must appear before their progeny).
- Unknown parents should be denoted as `0` or left blank.

**Example (`pedigree.csv`):**
```csv
Animal,Sire,Dam
A1,0,0
A2,0,0
A3,A1,A2
A4,A1,0
A5,A3,A4
```

---

##  Output Files

All generated files are placed in the same folder as the input CSV:

| File Name | Condition | Description |
| :--- | :--- | :--- |
| `Ainv_final.csv` | Always generated | Final deduplicated sparse $\mathbf{A}^{-1}$ in `row,col,value` triplet format. |
| `ainv_initial.csv` | Always generated | Raw unmerged triplets generated from Henderson's rules. |
| `ainv_sorted.csv` | Always generated | Row- and column-sorted triplets prior to merging. |
| `NRM_dense.csv` | Total animals $\le 100$ | Full dense Numerator Relationship Matrix ($\mathbf{A}$) with Animal ID headers. |

---

##  Methodology Overview

For each animal $i$ with sire $s$ and dam $d$, the inverse Mendelian sampling variance $\alpha_i$ is computed as:

$$\alpha_i = \begin{cases} 
\dfrac{1}{0.50} = 2.0 & \text{if both } s \text{ and } d \text{ are known} \\[8pt]
\dfrac{1}{0.75} = \dfrac{4}{3} & \text{if only one parent is known} \\[8pt]
1.0 & \text{if both parents are unknown}
\end{cases}$$

Using $\alpha_i$, contributions are added to $\mathbf{A}^{-1}$:
- $(i, i) \mathrel{+}= \alpha_i$
- $(i, s), (s, i), (i, d), (d, i) \mathrel{+}= -0.5\,\alpha_i$
- $(s, s), (d, d), (s, d), (d, s) \mathrel{+}= 0.25\,\alpha_i$

---

##  Notes & Limitations

- **Pedigree Ordering:** Ensure ancestors always precede offspring in the input CSV; otherwise, dense $\mathbf{A}$ calculations will reference uninitialized rows.
- **Inbreeding:** Mendelian sampling variances assume non-inbred parents ($F_s = F_d = 0$).
- **Windows Dependency:** External triplet sorting invokes `powershell`. On Linux/macOS, replace the `sort_command` with GNU `sort -t',' -k1,1n -k2,2n`.

---

##  Author

**Hadeeul Islam**  
Department of Animal Breeding and Genetics, Faculty of Animal Husbandry  
Bangladesh Agricultural University (BAU), Mymensingh, Bangladesh

---

##  License

This project is open-source and available under the [MIT License](LICENSE).
