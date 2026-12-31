These are the input files to reproduce the work:

> *From Molecular Insight to Mesoscale Membrane Remodeling: Curvature Generation by Arginine-Rich Cell-Penetrating Peptides*
> Katarína L. Baxová, Jovi Koikkara, Christoph Allolio
> bioRxiv 2025.04.14.648709; doi: https://doi.org/10.1101/2025.04.14.648709


The core idea is to start from same initial structure for the different cases of peptide coverage - specifically R9, K9 and no peptide (CNTRL). And run the MC simulation long enough to see effects illustrated in the manuscript.

The starting structure is either a Stomatocyte (`InvBud/`) or an Ellipsoid (`Pancake/`) of different Reduced Volume, with a 50% peptide coverage with either R9 (`R9/`) or K9 (`K9/`) or none (`CNTRL/`).

### Steps

1. Compile the binary from the `source/` files for eg:
```console
g++ -std=c++17 -fopenmp ./main.cpp -o organl.o -O3
```

2. Each of the subdirectories contain a .vtu starting file that can be visualized in Paraview. To start the simulation its required to convert this `.vtu` into an `.obj` and `props.txt`. To do this first copy the `PostProcessorOrganL_v6.1-3.py` into the directory and run
```console
python PostProcessorOrganL_v6.1-3.py [vtu-file-name].vtu
```

3. Use these outputs and the binary file and run each of them for atleast 200k MC steps. Example:
```console
cd examples/CPP-SmallMethods-inputs/R9/InvBud/inv_0.65
bash run.sh
```

4. Use the `PostProcessorOrganL_v6.1-3.py` and run it in each of the subdirectories. Example:
```console
cp PostProcessorOrganL_v6.1-3.py examples/CPP-SmallMethods-inputs/R9/InvBud/inv_0.65/
cd examples/CPP-SmallMethods-inputs/R9/InvBud/inv_0.65/
env NON_INTERACTIVE_MODE=true python ./PostProcessorOrganL_v6.1-3.py e -10000
```
to extract energies decompositions from both the vtu files (stored in `output/`) and the .log report files. This is compiled into corresponding .csv file. These files would look like so:

```
FileNo	Area	Volume	Ebind	Entropy	Energy_HF	ConstrEnergy	Interatn_E	TotalEnergy	V0
1000	31365.94198	499137.3541	-16623.3839	-89788.1644	2473.934301	2.47009005	0	-103935.1439	0.95556175
2000	31406.23299	500044.3626	-16586.5275	-89828.3346	2400.816954	1.32020335	0	-104012.7249	0.955456567
3000	31485.4657	501704.349	-16538.1012	-89831.8955	2443.101915	7.06137579	0	-103919.8334	0.955012092
4000	31442.49945	500488.6686	-16553.28192	-89863.5649	2395.982904	2.25118559	0	-104018.6127	0.954651464
5000	31435.24319	499765.9478	-16497.9553	-89828.6476	2420.86871	1.28621901	0	-103904.448	0.953603006
6000	31443.45495	499044.0376	-16540.4286	-89838.0943	2478.463936	1.06554174	0	-103898.9934	0.95185253
...
```

5. Finally use the `PostProcessorOrganL_v6.1-3.py` to compile the csv from the various subdirectories into a single file, via:
```console
cp PostProcessorOrganL_v6.1-3.py examples/CPP-SmallMethods-inputs/R9/InvBud/
cd examples/CPP-SmallMethods-inputs/R9/InvBud/
python ./PostProcessorOrganL_v6.1-3.py csv
```
These compile files looks like so:
```
Directory	Area	Area_std	Volume	Volume_std	Ebind	Ebind_std	Entropy	Entropy_std	EnergyHF	EnergyHF_std	ConstraintEnergy	ConstraintEnergy_std	InteratnE	InteratnE_std	TotalEnergy	TotalEnergy_std	V0	V0_std	Files
0.85	31439.3379	3.369582207	447901.3944	205.0933625	-16559.91538	4.548419573	-89859.11769	8.579933282	2602.838754	5.524117415	2.94968071	0.286022635	0	0	-103813.2446	9.461867089	0.854474112	0.000407763	200
0.75	31451.35716	3.591286127	393542.6758	190.1068767	-16565.0021	6.028480377	-89852.7835	7.616932943	2870.909756	7.011123413	2.081932033	0.240433337	0	0	-103544.7939	10.57950211	0.750342475	0.000387559	200
1	31516.52485	3.375748031	512445.3827	125.739023	-16561.51027	5.417680512	-89867.9354	7.713019001	2419.345795	6.549869198	30.21309765	0.522863107	0	0	-103979.8868	8.831322831	0.974016443	0.000202777	200
...
```

6. Plot these compiled csv files to reproduce the results.