## Output Files & Pipeline Breakdown

When executed, the program generates up to four CSV files in the same directory as the input pedigree. *(Note: The sample outputs included in this repository demonstrate a **20-animal pedigree** (`A001`–`A020`: 5 founders and 15 progeny), rather than the 180k benchmark dataset).*

| File Name | Generation Condition | Format | Role in Pipeline |
| :--- | :--- | :--- | :--- |
| **`ainv_initial.csv`** | Always generated | `Row,Col,Value` (Triplet) | Raw, unsorted Henderson's rules contributions (contains duplicate coordinates). |
| **`ainv_sorted.csv`** | Always generated | `Row,Col,Value` (Triplet) | Intermediate file with triplets sorted by `Row` and `Col` via PowerShell. |
| **`Ainv_final.csv`** | Always generated | `Row,Col,Value` (Triplet) | **Final sparse $\mathbf{A}^{-1}$ matrix** with all duplicate coordinates summed/merged. |
| **`NRM_dense.csv`** | Total animals $\le 100$ | Dense $N \times N$ Matrix | Full **Numerator Relationship Matrix ($\mathbf{A}$)** labeled with original Animal IDs. |

---

### Detailed File Descriptions

#### 1. `ainv_initial.csv` — Raw Henderson Triplets
* **What it indicates:** Stores the immediate, unmerged contributions to $\mathbf{A}^{-1}$ calculated sequentially for each animal $i$ using Henderson's rules.
* **Structure:** Each line is a `(Row, Col, Value)` coordinate triplet without a header.
  * Founders (e.g., animals `1`–`5` with unknown parents) contribute **1 entry**: `(i, i, 1.0)`.
  * Animals with both parents known (e.g., animal `6` onwards) contribute **9 entries** each: `(i, i, 2.0)`, four parent-offspring terms of `-1.0`, and four parent-parent terms of `+0.5`.
* **Sample Breakdown (20-animal run):** $5 \times 1 + 15 \times 9 = \mathbf{140\text{ raw rows}}$.

#### 2. `ainv_sorted.csv` — Coordinate-Sorted Triplets
* **What it indicates:** An intermediate staging file produced by sorting `ainv_initial.csv` in ascending order primarily by **Row index** and secondarily by **Column index**.
* **Purpose:** Groups identical `(Row, Col)` coordinates into contiguous blocks so they can be summed in a single linear pass without holding the entire matrix in RAM.
  * *Example:* For founder `1`, its three separate diagonal contributions (`1,1,0.5`, `1,1,0.5`, and `1,1,1.0`) appear consecutively at the top of this file.

#### 3. `Ainv_final.csv` — Final Deduplicated Sparse $\mathbf{A}^{-1}$
* **What it indicates:** The **final, production-ready sparse inverse relationship matrix ($\mathbf{A}^{-1}$)** used directly in Mixed Model Equations (MME) for BLUP genetic evaluation.
* **Structure:** Contains unique `(Row, Col, Value)` non-zero entries where all duplicate coordinates from `ainv_sorted.csv` have been merged into a single summed value.
  * *Example:* Animal `1`'s diagonal entries (`1.0 + 0.5 + 0.5`) are consolidated into `1,1, 2.00000000`.
* **Sample Breakdown (20-animal run):** Compressed from 140 raw triplets down to **110 unique non-zero elements**.

#### 4. `NRM_dense.csv` — Dense Numerator Relationship Matrix ($\mathbf{A}$)
* **What it indicates:** The complete $N \times N$ additive genetic relationship matrix ($\mathbf{A}$), generated automatically for small pedigrees ($N \le 100$) to allow easy inspection of inbreeding and coancestry.
* **Structure:** Includes both a header row and a first column mapped back to the original alphanumeric **Animal IDs** (`A001`–`A020`).
* **How to read the values:**
  * **Diagonal elements ($a_{ii} = 1 + F_i$):** Represent $1$ plus the animal's inbreeding coefficient ($F_i$). Non-inbred animals have `1.000000` (e.g., `A001`–`A010`), whereas inbred progeny show values $> 1$ (e.g., `A011` has `1.125000`, indicating $F = 0.125$ or $12.5\%$ inbreeding).
  * **Off-diagonal elements ($a_{ij}$):** Represent the additive genetic relationship between animals $i$ and $j$ (e.g., `0.500000` between parent `A001` and offspring `A006`).
