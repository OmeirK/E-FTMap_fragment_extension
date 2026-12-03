## Introduction

Each tsv file contains E-FTMap and vina scores obtained from the benchmarking virtual screening calculations reported in the paper.

Each column denotes the following:

1) ```Enamine_ID```: Compound ID in the enamine database
2) ```Mol_Smi```: Molecule SMILES
3) ```E-FTMap_Score```: E-FTMap overlap score from pharmacophore-based screen
4) ```Vina_Score```: Docking score from Autodock Vina
5) ```mcs_tanimoto```: Maximum Common Substructure tanimoto similarity to the nearest ChEMBL Neighbor
6) ```ChEMBL_Neighbor```: The ChEMBL/Compound ID for the experimentally validated binder with the highest ```mcs_tanimoto``` to the screened compound
7) ```aff_type```: The type of affinity measurement deposited for ```ChEMBL_Neighbor```
8) ```aff_val```: The value of the affinity measurement deposited for ```ChEMBL_Neighbor```
9) ```aff_unit```: The unit of measurement for ```aff_val```

