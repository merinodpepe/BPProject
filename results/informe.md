# Análisis energético de las interfaces de PKLR (PDB 2VGB)

Grupo: Yeray De Manuel, Òscar Miguel, Pepe Merino, Ivan Rodriguez. Código: https://github.com/merinodpepe/BPProject
Tablas completas: `results/resumen.md`; todos los números salen de `results/*/summary.txt`, `residues.csv`, `alascan.csv` y `variants/variants.csv`.

**Estado.** Pasos 1–5 hechos. **El análisis con FoldX (pregunta 6) NO se ha realizado**: FoldX requiere registro y no está instalado; el flujo está escrito (`scripts/foldx_workflow.py`) pero no se ha ejecutado ni verificado contra una salida real. Los valores de la sección 7 (variantes) y los residuos con energías muy positivas (sección 3) están afectados por colisiones estéricas: léase la sección 8.

## 1. Método

- **Estructura.** 2VGB (tetrámero A–D, 57–573 resueltos). Se eliminan heteroátomos (31 ligandos/iones y aguas por cadena, incluidos PGA/K⁺/Mn²⁺) y *altlocs* distintos de A. No se usó `biobb_structure_checking` (exige Modeller con licencia); no hay átomos de cadena lateral ausentes (REMARK 470 vacío), pero **no se reconstruyeron los tramos sin densidad** (cadena B: 167–174, 187–196, 229–236; cadena D: 167–171; extremos 47–56 y 574 en todas). Hidrógenos, cargas y tipos con `gmx pdb2gmx` (amber99sb-ildn, comb-rule 2) y `prepare_files_from_gromacs.py` del profesor.
- **Sistema** (`results/prep/prep_report.txt`): carga total −6 e; His: 36 HIE, 3 HID (A72, B72, D72) y 1 HIP (C72) elegidas automáticamente por pdb2gmx.
- **Energía** `ΔG(A-B) = ΔG_elec + ΔG_vdw + ΔG_solv(AB) − ΔG_solv(A) − ΔG_solv(B)`, estructura rígida, todos los pares atómicos entre cadenas sin corte. Electrostática `332.16·qᵢqⱼ/(ε(r)·r)` con Mehler–Solmajer; LJ con ε geométrica y σ aritmética; solvatación `Σ fsrf·ASA` (ASA de NACCESS sobre átomos pesados; `fsrf` de la tabla del profesor). La energía se reparte por residuo (la mitad de cada par a cada residuo; solvatación por átomo), y la suma por residuo reproduce el total (comprobado en `interaction_energy.py` y en `tests/`).
- **Interfaz por distancia.** Algún átomo pesado a < 5,5 Å de la otra cadena (contacto estricto 4,5 Å + 1,0 Å). La inspección visual en PyMOL no se pudo hacer de forma interactiva: se fijó 4,5 Å como contacto (distancia de vdW) y se comprobó con la curva energía–corte (`cobertura.png`).
- **Interfaces del tetrámero.** Con contactos: A–B, C–D (pequeña), A–C, B–D (grande); A–D y B–C no se tocan. Por simetría D2 se analizan los cuatro pares y se comparan A–B/C–D y A–C/B–D.

### Advertencias de las fuentes (resueltas)
- **Signo de Mehler–Solmajer:** se usa `+` en el denominador. Con `+`, ε(r) crece monótona de 1,35 (r→0) a 78,4 (r→∞); con `−` el denominador se anula a r≈6,5 Å (ε de −3·10⁴ a 6,5 Å), sin sentido físico. Comprobado en `tests/test_energy.py`.
- **σ de combinación:** el documento de reglas da media geométrica, pero la topología generada declara `comb-rule 2` (σ aritmética), así que se usa **aritmética** por defecto. Sensibilidad: ΔG(A–B) = −37,8 (aritmética) vs −54,2 kcal/mol (geométrica); ΔG(A–C) = −258,5 vs −262,6. La regla importa para la interfaz pequeña.

## 2. Resultados globales (kcal/mol)

| Par | elec | vdW | solv | **Total** | res. interfaz (5,5 Å) | % de E en la interfaz (5,5 Å / 8 Å) |
|---|---|---|---|---|---|---|
| A–B | −19,1 | −92,1 | +73,4 | **−37,8** | 79 | 64,5 / 88,0 |
| C–D | −25,1 | −133,4 | +76,4 | **−82,1** | 82 | 83,5 / 94,8 |
| A–C | −131,8 | −178,1 | +51,4 | **−258,5** | 159 | 90,0 / 97,0 |
| B–D | −134,0 | −228,7 | +40,7 | **−321,9** | 154 | 91,7 / 97,2 |

Los términos de solvatación son positivos: con los `fsrf` del profesor, enterrar átomos polares/N penaliza más de lo que ganan los carbonos. Pares "equivalentes" por simetría difieren (A–B −38 vs C–D −82; A–C −258 vs B–D −322); la correlación de la energía por residuo es 0,80 y 0,91. La diferencia se debe a colisiones en residuos concretos (sección 8) y a los tramos no resueltos de B y D.

## 3. Respuestas a las preguntas del enunciado

**1. ¿Qué residuos forman las interfaces?** Listas completas en `results/interface/interface_*.csv` (y por cadena en la salida de `scripts/interface.py`).
- *A–B / C–D (79/82 residuos, a < 5,5 Å)*: hélice 433–471 (Tyr433, Arg435, Phe438, Glu439, Arg442, Arg443, Leu447, Arg449, Glu453, Val454, Ile457, Glu461, Phe464, Lys465, Cys466/467), Met65–Thr68, Tyr487 y el extremo C-terminal 549–571 (Leu551, Ile553, Asn566–Val570).
- *A–C / B–D (159/154)*: extremo N-terminal 60–82 (Leu70, Asp77, Ile78, Asp79, Glu81), Lys179, Tyr218–Leu223, Asn242, His317, Val320, Lys321 y la región 337–397 (Arg337, Asp339, Ile342–Glu347, Lys348, Phe350, Leu351, Arg359, Arg382, Arg385, Asp390), más 413–444 (Met420, Ala423, Ile424, Glu427, Ala431, Gln436, Glu440).

**2. Distancia vs. energía.** Con interfaz energética = residuos con |E_res| ≥ 0,5 kcal/mol (umbral elegido por nosotros), el índice de Jaccard con la interfaz por distancia es 0,78 (A–B), 0,83 (A–C), 0,81 (B–D), 0,83 (C–D); Spearman(−distancia mínima, |E_res|) sobre todos los residuos de las dos cadenas = 0,71–0,79. Solo 2–6 residuos fuera del corte superan el umbral. La interfaz por distancia captura bien los residuos relevantes, pero **no** toda la energía: a 5,5 Å recoge 64,5 % (A–B) a 90 % (A–C); hacen falta ≈ 8 Å para 88–97 %, por la electrostática de largo alcance (ε(r) pequeña a corta distancia). Siguiendo la indicación del enunciado ("si no, ampliar el corte"), el corte de 8 Å es el adecuado para la energía y 5,5 Å para describir residuos.

**3. Energías por residuo.** `results/<par>/residuos_interfaz.png` (barras apiladas elec/vdW/solv y total por residuo de interfaz) y `cobertura.png`. Los más favorables: A–B: Val454 (−5,9), Met568, Leu447, Ile457, Lys465 (−4,2); A–C/B–D: Phe350 (−15), Ile78 (−8,5/−9,4), Lys348 (−8), Leu70, Leu351.

**4. ¿Ala-scanning = energías directas?** Muy parecido pero no igual. Spearman(E directa, ΔΔG_ala) = −0,90 (A–B), −0,83 (A–C), −0,86 (B–D), −0,92 (C–D) (negativo porque E más favorable ↔ ΔΔG mayor); el top-15 coincide en 11–14 de 15. Diferencias: (i) el Ala-scanning suma lo que se pierde al truncar la cadena lateral completa, incluidos los términos de solvatación del vecindario y del propio residuo libre; (ii) residuos con colisiones tienen ΔΔG_ala muy negativo (Arg442 −65 kcal/mol en A–B; Glu347 −83 en A–C), es decir, "mejoran" al quitarse: es un artefacto de rigidez, no un residuo que desestabilice de verdad. El Ala-scanning destaca Phe350 (+17,8), Lys348 (+14,5), Ile78 (+11,5), Arg385 (+11,3) y Glu427 (+11) en A–C/B–D, y Lys465 (+7,1), Val454, Val570, Ile457, Met568 en A–B/C–D.

**5. Interacciones concretas** (`pairs.csv`, clasificación geométrica en `interaction_energy.py`: sal < 4 Å entre N/O de residuos de carga opuesta; puente de H N/O–N/O < 3,5 Å; hidrofóbica C–C < 4,5 Å entre residuos apolares).
- *A–B/C–D:* puentes salinos Arg442–Glu461 (−7,3), Arg443–Glu439 (−5,1), Arg443–Asp67 (−4,3) y Glu453–Lys465; núcleo hidrofóbico Val454, Ile457, Leu447, Met568 (Met568–Met568, hidrofóbica con puente de H), Val570.
- *A–C/B–D:* red de puentes salinos Lys348–Glu427 (−10), Lys348–Glu81 (−7), Lys321–Asp77 (−7), Arg385–Asp221 (−6,6), Lys179–Glu416 (−5,7); puentes de H Asp79–His317, Arg337–Arg385; y un núcleo hidrofóbico con Phe350 (solvatación −8,9), Ile78, Leu70, Leu351.
La clasificación geométrica es orientativa: algunos pares con etiqueta "other/vdW" (p. ej. Glu453–Lys465) son interacciones electrostáticas a distancia > 4 Å.

**6. Comparación con FoldX.** **No realizada** (ver estado). Pendiente de ejecutar `foldx_workflow.py` con el binario.

## 4. Variantes de PKLR en la interfaz (UniProt P30613)

32 variantes puntuales de UniProt caen en las interfaces analizadas (numeración UniProt = 2VGB, DBREF 47–574). Se sustituyó el residuo en las 4 cadenas (PyMOL, rotámero de menor *strain*), se reparametrizó con pdb2gmx y se recalculó ΔG; ΔΔG = ΔG(mutante) − ΔG(wt), positivo = interfaz menos estable (`results/variants/variants.csv`). Los valores > ≈ 20 kcal/mol (G358E 1,6·10⁶, N393K 7·10³, R385W 4·10³, G341A/D, G458D, A431T, A392T, A352D, N566K, K348N) son **colisiones estéricas del rotámero sin relajar, no energías interpretables**. Con valores moderados (< 11): R359C (+3,9, "Aomori"), R359H (+3,4), R337Q (+3,1), E387G (+3,1), R569Q (+5,3), V320L (+10,4) y E427D (+15,6)/E427A (+20,9) como desestabilizaciones de sales/enlaces por pérdida de carga; D390N, G222A, N393S, A468G/V y T384M (descrita sin cambio conformacional) quedan en ±3 kcal/mol, compatibles con efecto cero sobre la interfaz. Todas las variantes de la lista están anotadas en UniProt como asociadas a deficiencia de PK (CNSHA2); no se comparó con PMut.

## 5. Figuras (PyMOL)

`results/<par>/interfaz_<par>.png` (y `.pse`): cadenas en verde/azul, los 8 residuos con mayor ΔΔG_ala por cadena como bastones y las 8 interacciones residuo-residuo más favorables como líneas discontinuas (rojo: puente salino; naranja: puente de H; gris: otras). Sin ray-tracing por rapidez (`--ray` para calidad final).

## 6. Validez de las aproximaciones (paso 2)

- **Estructura rígida / sin relajar.** Es la limitación principal: hidrógenos colocados sin minimización y cadenas laterales de cristal dan solapamientos (Arg442–Arg442 a 2,4 Å N–N entre cadenas A y B; Glu347/Ala423) con repulsiones vdW de decenas de kcal/mol que dominan algunos residuos. Una minimización breve antes del cálculo, o un corte suave del término r⁻¹², mejoraría el resultado. Además la rigidez impide que el mutante a Ala o la variante se acomode.
- **Heteroátomos despreciables.** Se eliminaron PGA, K⁺, Mn²⁺ y aguas; las aguas interfaciales y los iones cerca de la interfaz podrían mediar interacciones (p. ej. el contacto Arg442–Arg442 puede estar compensado en el cristal por una molécula eliminada).
- **Solvatación solo por superficie con todos los tipos de átomo.** No contiene el apantallamiento polar real (Poisson–Boltzmann); explica solvataciones positivas grandes (+40…+76 kcal/mol) que contrarrestan vdW/elec. La tabla `fsrf` es la del script del profesor (no verificada contra su fuente original).
- **ε(r) de Mehler–Solmajer** sustituye al solvente de forma efectiva, pero no distingue entornos enterrados/expuestos.
- **Sin entropía** (traslacional/rotacional, de cadenas laterales): las ΔG son entalpías efectivas, no energías libres de asociación comparables con experimentos.
- **Interfaz entre pares aislados**: A–C se calcula como dímero, ignorando que en el tetrámero B y D rodean ambas cadenas.

## 7. Qué no se ha comprobado / riesgos

1. FoldX (pregunta 6) no ejecutado; `foldx_workflow.py` sin probar frente a una salida real.
2. Tramos sin densidad (cadenas B y D) no reconstruidos; las energías de B–D y A–B/C–D pueden depender de ello.
3. Sin minimización: residuos con repulsiones espurias (Arg442, Glu347, Ala423) sesgan los totales por residuo y el Ala-scanning.
4. Los ΔΔG de variantes dependen del rotámero y están dominados por colisiones en la mitad de los casos.
5. Corte de 5,5 Å y umbral energético 0,5 kcal/mol son decisiones propias del grupo, no valores del enunciado.
6. No se hizo la parte opcional (interfaz por energía con algoritmo propio, PBSA).
7. Interfaz de la "Biological assembly" del PDB: se usó el tetrámero de las coordenadas (REMARK 350: tetramérica, una sola copia), sin comparar con PDBe.
