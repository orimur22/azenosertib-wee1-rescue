# Project 2: Recent Oncology Drug Rescue — Azenosertib (`CHEMBL5095036`)

> **[Interactive Compound Explorer](04_validation_and_showcase/azenosertib_rescue_explorer.html)**

## 1. Clinical & Translational Bottleneck (`ClinicalTrials.gov` + `ChEMBL`)
- **Asset & Target:** **Azenosertib** (`ZN-c3`, `CHEMBL5095036`), selective human **WEE1** tyrosine kinase inhibitor (`CHEMBL5491`, $IC_{50} = 1.3\,\text{nM}$, $p\text{ChEMBL} = 8.89$; cellular $IC_{50} = 112\text{–}382\,\text{nM}$ across colorectal organoids, OVCAR-3, NCI-H446, WiDr, LoVo).
- **Recent Clinical Failure:** Phase 2 trial **`NCT06015659`** (updated **2026-10-27**) — *"Study stopped early due to reaching the minimum number of DLTs required for halting the study due to toxicity."*

## 2. Failure Diagnosis (`RDKit` + `PDB: 5V5Y`)
Parent Azenosertib carries **three fixable medicinal chemistry liabilities**:
1. **PAINS (`anil_di_alk_A(478)`):** Electron-rich *para*-piperazinyl-aniline (`Nc3ccc(N4CCN(C)CC4)cc3`), a reactive-metabolite / quinone-diimine bioactivation motif.
2. **Brenk (`isolated_alkene`):** Labile **N-allyl** (`C=CCn1...`) substituent.
3. **Lipinski Ro5 Violation:** `MW = 526.65 Da > 500` (`QED = 0.3540`, `SA_Score = 3.72`).

![Azenosertib and Top Rescued Leads](04_validation_and_showcase/top_azenosertib_leads.png)

## 3. Surgical Remodeling & Multi-Objective Validation
We designed **8 surgical analogs** preserving the **2-aminopyrazolo[3,4-d]pyrimidin-3-one** WEE1 ATP-hinge core and the chiral **bicyclopentanol-pyridine** back-pocket motif. **7 of 8** are 100% clean across PAINS, Brenk, and NIH alerts:

| Pareto Rank | Candidate ID | Rescue Strategy | MW | QED | SA_Score | Ro5 Violations | `AZD1775` 3D Shape Sim | `CYS 379` Hinge (Å) | Alerts |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| *Ref* | `Parent_Azenosertib` | Parent asset | 526.65 | 0.3540 | 3.72 | 1 | 0.420 | 2.23 | PAINS + Brenk |
| **1** | **`AZ-06_Me_PipC`** | `N-Me` + C-linked piperidine | **499.62** | **0.4326** | **3.69** | **0** | **0.455** | **2.24** | **Clean** |
| 2 | **`AZ-03_Me_AzaPip`** | `N-Me` + aza-pyridine | 501.60 | 0.4231 | 3.75 | 1 | 0.443 | 2.28 | **Clean** |
| 2 | `AZ-01_Et_PipC` | `N-Et` + C-linked piperidine | 513.65 | 0.4004 | 3.72 | 1 | 0.463 | 2.22 | **Clean** |
| 3 | **`AZ-08_Et_MorphAza`** | `N-Et` + morpholino-pyridine | 502.58 | 0.4093 | 3.77 | 1 | **0.489** | 2.45 | **Clean** |

## 4. Synthesis Feasibility (`AZ-06_Me_PipC`)
- Mapped to a concise 3-step convergent `Cu-arylation → mCPBA oxidation → SNAr` route using commercial **`4-(1-methylpiperidin-4-yl)aniline`** (`PubChem CID 21959529`) ([az06_synthesis_plan.md](04_validation_and_showcase/az06_synthesis_plan.md)).

## 5. Conclusion & Next Steps
**`AZ-06_Me_PipC`** eliminates both structural alerts (`PAINS` + `Brenk`), resolves the Lipinski `MW > 500` violation (`499.62 Da`, `0` violations), improves `QED` (`0.354` $\rightarrow$ `0.433`), and preserves steric-clash-free WEE1 `CYS 379` hinge geometry (`2.24 Å`) in `PDB: 5V5Y`.

*(Note: The public `google/cellgemma` Hugging Face Space returned incomplete SSE streams during this session, so CellGemma A549/K562 transcriptomic profiling is queued as an immediate computational follow-up alongside biochemical WEE1 $IC_{50}$ and HLM GSH-trapping validation.)*
