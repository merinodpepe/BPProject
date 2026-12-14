## Energia de interaccion por interfaz (kcal/mol, sigma aritmetica)

| Par | elec | vdW | solv | **Total** | res. contacto (4.5 A) | res. interfaz (5.5 A) | % E en interfaz 5.5 A | % E a 8 A | Jaccard dist/energia | rho(-dist,\|E\|) |
|---|---|---|---|---|---|---|---|---|---|---|
| A-B | -19.1 | -92.1 | 73.4 | **-37.8** | 64 | 79 | 64.5 | 88.0 | 0.78 | 0.71 |
| A-C | -131.8 | -178.1 | 51.4 | **-258.5** | 128 | 159 | 90.0 | 97.0 | 0.83 | 0.79 |
| B-D | -134.0 | -228.7 | 40.7 | **-321.9** | 124 | 154 | 91.7 | 97.2 | 0.81 | 0.78 |
| C-D | -25.1 | -133.4 | 76.4 | **-82.1** | 66 | 82 | 83.5 | 94.8 | 0.83 | 0.73 |

## Simetria del tetramero (D2): pares equivalentes

- A-B = -37.8 vs C-D = -82.1 kcal/mol; Spearman de E por residuo (1008 residuos): 0.80
- A-C = -258.5 vs B-D = -321.9 kcal/mol; Spearman de E por residuo (1003 residuos): 0.91

## Interfaz A-B

Residuos con energia directa mas favorable / desfavorable:

| Residuo | elec | vdW | solv | total |
|---|---|---|---|---|
| A:Val454 | 0.05 | -4.70 | -1.22 | -5.88 |
| B:Val454 | 0.05 | -4.53 | -1.23 | -5.71 |
| B:Met568 | -1.29 | -3.82 | 0.20 | -4.90 |
| A:Met568 | -1.29 | -3.72 | 0.21 | -4.80 |
| B:Leu447 | -0.30 | -2.82 | -1.45 | -4.57 |
| A:Ile457 | 0.09 | -3.45 | -0.94 | -4.31 |
| A:Lys465 | -2.82 | -6.06 | 4.65 | -4.22 |
| B:Ile457 | 0.08 | -3.26 | -0.94 | -4.12 |
| B:Arg449 | -1.60 | -3.31 | 8.50 | 3.59 |
| A:Arg449 | -2.02 | -2.51 | 10.01 | 5.48 |
| A:Arg442 | 6.55 | 19.89 | 8.52 | 34.96 |
| B:Arg442 | 6.95 | 20.28 | 8.19 | 35.42 |

Interacciones residuo-residuo mas favorables (elec+vdW):

| Par | E (kcal/mol) | tipo |
|---|---|---|
| A:ARG442 - B:GLU461 | -7.27 | salt-bridge+H-bond |
| A:GLU461 - B:ARG442 | -5.75 | salt-bridge |
| A:ARG443 - B:GLU439 | -5.11 | salt-bridge+H-bond |
| A:GLU439 - B:ARG443 | -4.90 | salt-bridge+H-bond |
| A:GLU453 - B:LYS465 | -4.79 | other/vdW |
| A:ASP67 - B:ARG443 | -4.30 | salt-bridge+H-bond |
| A:LYS465 - B:GLU453 | -4.26 | other/vdW |
| A:ARG443 - B:ASP67 | -4.11 | salt-bridge+H-bond |
| A:MET568 - B:MET568 | -3.97 | H-bond+hydrophobic |
| A:LEU447 - B:LYS465 | -3.68 | other/vdW |
| A:LYS465 - B:LEU447 | -3.28 | other/vdW |
| A:PRO446 - B:LYS465 | -2.87 | H-bond |

Ala-scanning (67 residuos sin Gly/Ala): Spearman(E directa, ddG_ala) = -0.90; coincidencia del top-15: 11/15

| Residuo | ddG_ala | elec | vdW | solv |
|---|---|---|---|---|
| A:Lys465 | 7.10 | 4.94 | 6.95 | -4.79 |
| B:Lys465 | 7.09 | 4.60 | 7.56 | -5.07 |
| B:Val454 | 5.69 | 0.05 | 4.95 | 0.70 |
| A:Val454 | 5.60 | 0.08 | 4.83 | 0.69 |
| B:Val570 | 4.92 | -0.07 | 5.06 | -0.06 |
| A:Ile457 | 4.79 | -0.02 | 4.45 | 0.36 |
| B:Met568 | 4.61 | -0.02 | 3.96 | 0.67 |
| A:Met568 | 4.54 | -0.01 | 3.81 | 0.73 |
| B:Ile457 | 4.43 | -0.03 | 4.21 | 0.25 |
| B:Leu447 | 4.41 | 0.06 | 2.56 | 1.80 |
| ... | | | | |
| B:Asn566 | -7.54 | 2.51 | -5.33 | -4.72 |
| A:Asn566 | -7.56 | 2.99 | -5.46 | -5.09 |
| A:Arg442 | -64.79 | -13.59 | -40.76 | -10.44 |
| B:Arg442 | -65.67 | -14.29 | -41.38 | -10.00 |

## Interfaz A-C

Residuos con energia directa mas favorable / desfavorable:

| Residuo | elec | vdW | solv | total |
|---|---|---|---|---|
| C:Phe350 | -0.01 | -6.15 | -8.87 | -15.03 |
| A:Phe350 | -0.01 | -5.38 | -8.82 | -14.21 |
| A:Ile78 | -0.85 | -5.38 | -2.25 | -8.48 |
| C:Lys348 | -7.99 | -3.82 | 3.57 | -8.24 |
| A:Lys348 | -8.92 | -2.63 | 3.47 | -8.07 |
| C:Ile78 | -0.84 | -4.85 | -2.24 | -7.93 |
| C:Leu70 | -1.05 | -4.86 | -1.92 | -7.82 |
| A:Leu351 | -0.02 | -5.94 | -1.58 | -7.54 |
| A:Ala423 | -0.12 | 7.14 | -0.34 | 6.68 |
| C:Arg382 | -0.96 | 0.84 | 6.98 | 6.86 |
| A:Glu347 | -0.24 | 38.36 | -0.56 | 37.56 |
| C:Ala423 | -0.14 | 42.60 | -0.38 | 42.07 |

Interacciones residuo-residuo mas favorables (elec+vdW):

| Par | E (kcal/mol) | tipo |
|---|---|---|
| A:LYS348 - C:GLU427 | -9.98 | salt-bridge+H-bond |
| A:GLU427 - C:LYS348 | -9.82 | salt-bridge+H-bond |
| A:LYS348 - C:GLU81 | -7.15 | salt-bridge+H-bond |
| A:LYS321 - C:ASP77 | -7.13 | salt-bridge+H-bond |
| A:GLU81 - C:LYS348 | -6.86 | salt-bridge+H-bond |
| A:ARG385 - C:ASP221 | -6.56 | salt-bridge+H-bond |
| A:LYS179 - C:GLU416 | -5.71 | salt-bridge+H-bond |
| A:ASP77 - C:LYS321 | -5.53 | salt-bridge |
| A:ASP79 - C:HIS317 | -4.93 | H-bond |
| A:ARG337 - C:ARG385 | -4.90 | H-bond |
| A:ARG385 - C:ARG337 | -4.86 | H-bond |
| A:LYS321 - C:ASP79 | -4.70 | other/vdW |

Ala-scanning (131 residuos sin Gly/Ala): Spearman(E directa, ddG_ala) = -0.83; coincidencia del top-15: 12/15

| Residuo | ddG_ala | elec | vdW | solv |
|---|---|---|---|---|
| C:Phe350 | 17.78 | 0.12 | 9.13 | 8.53 |
| A:Phe350 | 16.05 | 0.08 | 7.55 | 8.42 |
| C:Lys348 | 14.55 | 16.08 | 4.41 | -5.94 |
| A:Lys348 | 13.89 | 17.90 | 1.69 | -5.70 |
| A:Ile78 | 11.50 | 0.22 | 8.64 | 2.64 |
| A:Arg385 | 11.29 | 11.16 | 10.96 | -10.84 |
| C:Ile78 | 11.12 | 0.20 | 8.21 | 2.71 |
| A:Glu427 | 10.96 | 6.83 | 4.47 | -0.33 |
| C:Glu427 | 10.48 | 8.42 | 2.45 | -0.40 |
| C:Leu70 | 8.48 | 0.29 | 6.95 | 1.25 |
| ... | | | | |
| A:Gln372 | -9.39 | 4.17 | -8.96 | -4.60 |
| C:Arg382 | -11.28 | 1.82 | -4.11 | -8.99 |
| C:Glu347 | -13.02 | 0.61 | -13.30 | -0.32 |
| A:Glu347 | -83.30 | 0.72 | -83.97 | -0.04 |

## Interfaz B-D

Residuos con energia directa mas favorable / desfavorable:

| Residuo | elec | vdW | solv | total |
|---|---|---|---|---|
| D:Phe350 | -0.01 | -6.17 | -8.90 | -15.08 |
| B:Phe350 | -0.01 | -5.91 | -8.88 | -14.80 |
| B:Ile78 | -1.00 | -6.12 | -2.26 | -9.39 |
| D:Ile78 | -0.74 | -6.29 | -2.25 | -9.28 |
| D:Lys348 | -8.41 | -4.41 | 3.69 | -9.14 |
| B:Lys348 | -8.34 | -4.29 | 3.56 | -9.07 |
| D:Leu70 | -0.93 | -4.63 | -1.93 | -7.49 |
| B:Leu70 | -1.14 | -4.45 | -1.79 | -7.38 |
| B:Glu347 | -0.20 | 15.08 | -0.46 | 14.42 |
| D:Ala423 | -0.14 | 17.41 | -0.34 | 16.94 |
| D:Glu347 | -0.32 | 19.93 | -0.37 | 19.24 |
| B:Ala423 | -0.14 | 22.11 | -0.35 | 21.63 |

Interacciones residuo-residuo mas favorables (elec+vdW):

| Par | E (kcal/mol) | tipo |
|---|---|---|
| B:GLU427 - D:LYS348 | -9.88 | salt-bridge+H-bond |
| B:LYS348 - D:GLU427 | -9.69 | salt-bridge+H-bond |
| B:GLU81 - D:LYS348 | -7.32 | salt-bridge+H-bond |
| B:LYS348 - D:GLU81 | -7.22 | salt-bridge+H-bond |
| B:ASP221 - D:ARG385 | -7.16 | salt-bridge+H-bond |
| B:ARG385 - D:ASP221 | -6.70 | salt-bridge+H-bond |
| B:LYS321 - D:ASP77 | -6.50 | salt-bridge+H-bond |
| B:ASP77 - D:LYS321 | -6.30 | salt-bridge+H-bond |
| B:ARG385 - D:ARG337 | -5.16 | H-bond |
| B:ASP79 - D:HIS317 | -5.13 | H-bond |
| B:HIS317 - D:ASP79 | -5.11 | H-bond |
| B:ARG337 - D:ARG385 | -4.98 | H-bond |

Ala-scanning (127 residuos sin Gly/Ala): Spearman(E directa, ddG_ala) = -0.86; coincidencia del top-15: 12/15

| Residuo | ddG_ala | elec | vdW | solv |
|---|---|---|---|---|
| D:Phe350 | 17.63 | 0.12 | 9.05 | 8.46 |
| B:Phe350 | 17.30 | 0.10 | 8.68 | 8.52 |
| D:Lys348 | 16.59 | 16.95 | 5.64 | -6.01 |
| B:Lys348 | 16.18 | 16.78 | 5.35 | -5.94 |
| D:Arg385 | 13.11 | 12.61 | 11.38 | -10.87 |
| B:Ile78 | 11.53 | 0.20 | 8.58 | 2.76 |
| D:Ile78 | 11.43 | 0.20 | 8.64 | 2.58 |
| B:Glu427 | 11.16 | 6.93 | 4.36 | -0.13 |
| D:Glu427 | 10.76 | 7.42 | 3.61 | -0.27 |
| B:Arg385 | 10.21 | 11.93 | 9.17 | -10.89 |
| ... | | | | |
| D:Gln436 | -1.05 | -1.40 | 3.38 | -3.04 |
| B:Met420 | -1.23 | -0.01 | -1.85 | 0.63 |
| B:Glu347 | -36.79 | 0.75 | -37.41 | -0.13 |
| D:Glu347 | -46.62 | 0.95 | -47.23 | -0.34 |

## Interfaz C-D

Residuos con energia directa mas favorable / desfavorable:

| Residuo | elec | vdW | solv | total |
|---|---|---|---|---|
| C:Val454 | 0.05 | -4.54 | -1.25 | -5.75 |
| C:Val570 | -1.66 | -3.69 | 0.15 | -5.20 |
| D:Val454 | 0.05 | -3.91 | -1.24 | -5.10 |
| D:Ile457 | 0.10 | -3.83 | -0.93 | -4.66 |
| C:Leu447 | -0.44 | -2.62 | -1.42 | -4.48 |
| D:Leu447 | -0.46 | -2.29 | -1.59 | -4.34 |
| C:Ile457 | 0.08 | -3.37 | -0.99 | -4.27 |
| D:Val570 | -1.83 | -2.52 | 0.13 | -4.22 |
| D:Arg443 | -0.84 | -2.26 | 8.40 | 5.30 |
| C:Arg435 | 1.99 | -0.65 | 4.02 | 5.35 |
| D:Arg442 | 2.28 | -0.91 | 8.14 | 9.51 |
| C:Arg442 | 2.42 | -0.71 | 7.93 | 9.64 |

Interacciones residuo-residuo mas favorables (elec+vdW):

| Par | E (kcal/mol) | tipo |
|---|---|---|
| C:GLU461 - D:ARG442 | -7.33 | salt-bridge+H-bond |
| C:ARG442 - D:GLU461 | -6.41 | salt-bridge |
| C:GLU439 - D:ARG443 | -4.74 | salt-bridge+H-bond |
| C:ASP67 - D:ARG443 | -4.61 | salt-bridge+H-bond |
| C:ARG443 - D:ASP67 | -4.56 | salt-bridge+H-bond |
| C:ARG443 - D:GLU439 | -4.42 | salt-bridge+H-bond |
| C:GLU453 - D:LYS465 | -3.91 | other/vdW |
| C:LEU447 - D:LYS465 | -3.78 | other/vdW |
| C:LYS465 - D:LEU447 | -3.77 | other/vdW |
| C:LYS465 - D:GLU453 | -3.77 | other/vdW |
| C:VAL570 - D:ASN566 | -3.61 | H-bond |
| C:GLU461 - D:ILE457 | -3.27 | other/vdW |

Ala-scanning (68 residuos sin Gly/Ala): Spearman(E directa, ddG_ala) = -0.92; coincidencia del top-15: 14/15

| Residuo | ddG_ala | elec | vdW | solv |
|---|---|---|---|---|
| D:Lys465 | 6.68 | 4.23 | 7.47 | -5.02 |
| C:Lys465 | 5.97 | 4.71 | 6.42 | -5.17 |
| C:Val454 | 5.62 | 0.07 | 4.88 | 0.68 |
| D:Ile457 | 5.51 | -0.01 | 5.21 | 0.31 |
| C:Met568 | 4.89 | -0.00 | 4.26 | 0.64 |
| D:Met568 | 4.77 | 0.02 | 4.13 | 0.62 |
| D:Val454 | 4.71 | 0.10 | 3.96 | 0.65 |
| D:Val570 | 4.71 | -0.01 | 4.81 | -0.09 |
| C:Ile457 | 4.60 | -0.04 | 4.29 | 0.35 |
| C:Val570 | 4.19 | -0.06 | 4.36 | -0.11 |
| ... | | | | |
| D:Arg443 | -6.52 | 1.44 | 3.31 | -11.27 |
| C:Arg435 | -6.76 | -4.00 | 0.85 | -3.61 |
| D:Arg442 | -14.30 | -5.10 | 0.80 | -10.00 |
| C:Arg442 | -14.71 | -5.33 | 0.48 | -9.86 |

## Sensibilidad a la regla de combinacion de sigma

| Par | aritmetica | geometrica |
|---|---|---|
| A-B | -37.8 | -54.2 |
| A-C | -258.5 | -262.6 |

## Variantes de UniProt (P30613) en la interfaz: ddG = dG(mutante) - dG(wt), kcal/mol

| Variante | ddG AB | ddG AC | Descripcion UniProt |
|---|---|---|---|
| G358E |  | 1556476.9 | in CNSHA2 |
| N393K |  | 7488.9 | in CNSHA2; dbSNP:rs1168490341 |
| R385W |  | 4346.4 | in CNSHA2 |
| G341A |  | 802.4 | in CNSHA2; dbSNP:rs1227427396 |
| G458D | 762.0 |  | in CNSHA2; dbSNP:rs755522396 |
| G341D |  | 747.9 | in CNSHA2 |
| A431T |  | 439.6 | in CNSHA2; dbSNP:rs762591322 |
| A392T |  | 253.1 | in CNSHA2; dbSNP:rs1403323591 |
| A352D |  | 144.7 | in CNSHA2; dbSNP:rs1240481888 |
| N566K | 40.0 |  | in CNSHA2 |
| K348N |  | 35.3 | in CNSHA2; Kamata |
| E427A |  | 20.9 | in CNSHA2 |
| E427D |  | 15.6 | in CNSHA2 |
| V320L |  | 10.4 | in CNSHA2; dbSNP:rs549295725 |
| R569Q | 5.3 |  | in CNSHA2; dbSNP:rs61755431 |
| L73P |  | 4.7 | in CNSHA2 |
| R359C |  | 3.9 | in CNSHA2; Aomori; dbSNP:rs138871700 |
| R359H |  | 3.4 | in CNSHA2; dbSNP:rs1376070580 |
| E387G |  | 3.1 | in CNSHA2 |
| R337Q |  | 3.1 | in CNSHA2; dbSNP:rs1167329263 |
| R337P |  | 2.1 | in CNSHA2 |
| D339H |  | 1.2 | in CNSHA2; dbSNP:rs747097960 |
| N361D |  | 0.8 | in CNSHA2; dbSNP:rs765903674 |
| I342F |  | 0.2 | in CNSHA2 |
| A468G | 0.2 |  | in CNSHA2; dbSNP:rs750540943 |
| L374P |  | 0.1 | in CNSHA2 |
| D390N |  | -0.0 | in CNSHA2; Mantova; almost complete inactivation; dbSNP:rs147034239 |
| G222A |  | -0.1 | in CNSHA2; Katsushika |
| A468V | -0.3 |  | in CNSHA2; Hadano |
| N393S |  | -0.3 | in CNSHA2; Paris; dbSNP:rs776594413 |
| S80P |  | -1.5 | in CNSHA2 |
| T384M |  | -2.6 | in CNSHA2; Tokyo/Beirut; no conformational change; dbSNP:rs74315362 |
