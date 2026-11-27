# Diseño del paper: redes multicapa en AD

Marcas: `[x]` hecho o programado · `[ ]` por hacer.

## Mapa del paper

Pregunta central: **¿qué distingue la regulación multiómica (metilación, miRNA, expresión) del cerebro con AD de la del cerebro control?**

| Bloque | Objetivo | Preguntas | Análisis | Figura | Estado |
|---|---|---|---|---|---|
| Base: features y arquitectura | O1, O2 | P1, P2 | A-D1, A-T1–A-T5, A-F1 | Fig 1, Tabla 1 | `[x]` programado |
| **H1.** AD coordina otros genes y procesos | O3 | P3, P4 | A-F4, A-F5 | Fig 1a, Fig 2 | `[ ]` |
| **H2.** AD pierde coordinación metilación–expresión | O4 | P5, P6, P7 | A-C1, A-C2, A-V1 | Fig 3 | `[ ]` |
| **H3.** Los procesos de AD tienen reguladores identificables | O5 | P8, P9, P10 | A-R1, A-R2, A-F2, A-V1–A-V3 | Fig 4 | `[ ]` |

Siguientes pasos, en orden:

1. `[ ]` **H2**
2. `[ ]` Fijar la lista de categorías "de AD" para H1 **antes** de ver el enriquecimiento.
3. `[ ]` **H1**: enriquecimiento de los genes de RNA con universo definido.
4. `[ ]` **H3**: necesita los procesos de H1 y de las comunidades (A-F1), la lista de TFs (humantfs) y el nulo.
5. `[ ]` Validación con bases de datos (A-V1–A-V3), que sirve a H2 y H3.

---

## 1. Punto de partida

### Datos y flujo

- Cohorte ROSMAP: sujetos con las 3 ómicas y diagnóstico AD o control (DSM-5). **102 AD y 71 controles.**
- Capas: metilación (450k), RNA-seq y miRNA (NanoString). Preprocesamiento en `workflow/scripts/1.2`–`2.7`.
- SGCCA por separado en cada condición (como Ochoa 2023), `ncomp = 1`, más estabilidad por bootstrap
  (`3.4_fit_SGCCA_&_stability.R`; frecuencia ≥ 0.8 y FDR < 0.05). Los features estables son los nodos de las redes.
- Red multicapa por condición con ARACNe-AP (las 3 capas en una sola matriz, todos los features como reguladores, 200 bootstraps, p = 1E-8); después se quitan las aristas CpG–CpG.

### Redes (`results/03_multilayer_network/edgeTypes_{AD,control}.tsv`)

| | AD | control |
|---|---|---|
| Muestras | 102 | 71 |
| CpGs / genes / miRNAs | 4,447 / 208 / 8 | 4,292 / 206 / 10 |
| Aristas CpG–CpG (quitadas) | 45,373 | 27,737 |
| CpG–gen | 518 | 1,386 |
| CpG–miRNA | 250 | 226 |
| gen–gen | 1,924 | 2,466 |
| gen–miRNA | 9 | 7 |
| miRNA–miRNA | 10 | 10 |
| **Aristas en la red final** | **2,711** | **4,095** |

### Limitaciones (van en el texto)

1. **n distinto (102 contra 71).** El umbral de MI de ARACNe-AP depende del número de muestras. El n no se iguala; las diferencias de tamaño de red no se interpretan como efecto de AD.
2. **Nodos distintos.** Entre los nodos con aristas, las dos redes comparten **1 CpG, 7 genes y 0 miRNAs** (de 691/1,209 CpGs, 208/206 genes y 8/10 miRNAs). Por eso AD y control se comparan por función y por proporciones, no arista por arista.
3. **Capa de miRNA muy chica** (8–10 features): sus conclusiones son descriptivas. 2 de los 10 miRNAs de control son   virales (`ebv-miR-BART5`, `kshv-miR-K12-2`) y se quedan en la red.


### Referencias de método

- Ochoa S, de Anda-Jáuregui G, Hernández-Lemus E (2021). An information theoretical multilayer network approach to
  breast cancer transcriptional regulation. *Front Genet* 12:617512.
  [PMC8014033](https://pmc.ncbi.nlm.nih.gov/articles/PMC8014033/)
  Hipótesis: "los nodos con papel regulatorio pueden regular el proceso biológico asociado". Historia: en cáncer la
  regulación epigenética gana peso frente a la transcripcional y la de miRNAs.
- Ochoa S, Hernández-Lemus E (2023). Functional impact of multi-omic interactions in breast cancer subtypes.
  *Front Genet* 13:1078609. [PMC9850112](https://pmc.ncbi.nlm.nih.gov/articles/PMC9850112/)
  SGCCA por subtipo y luego MI. Comparan subtipos por función (UpSet, Jaccard por función, Fisher sobre GOslim), no
  por aristas, porque los nodos son distintos.
- Lachmann A et al. (2016). ARACNe-AP: gene network reverse engineering through adaptive partitioning inference of
  mutual information. *Bioinformatics* 32:2233–2235. [PMC4937200](https://pmc.ncbi.nlm.nih.gov/articles/PMC4937200)

No encontré trabajos que hagan redes multiómicas de MI (metilación + miRNA + expresión) en AD; los más cercanos usan machine learning o modelos de grafos sobre ROSMAP. Hay que buscar mejor antes de afirmar la novedad en el texto.

---

## 2. Objetivos

### Objetivo general

Caracterizar las redes de regulación multicapa (metilación del DNA, mRNA y miRNA) de la DLPFC de sujetos con AD y controles para identificar qué genes, procesos y relaciones entre capas distinguen al cerebro con AD.

### Objetivos específicos

- **O1.** Seleccionar con SGCCA y estabilidad los features de cada ómica que co-varían entre capas, en AD y en control.
- **O2.** Inferir una red multicapa por condición con ARACNe-AP y describir su arquitectura (núcleo, puentes entre capas y módulos).
- **O3.** Comparar los genes y las funciones biológicas del eje multiómico de AD y de control. *(H1)*
- **O4.** Comparar el peso de las relaciones metilación–expresión en las redes de AD y de control. *(H2)*
- **O5.** Identificar los reguladores (CpGs, miRNAs, TFs) de los procesos característicos de AD, y cuántos están respaldados por bases de datos. *(H3)*

---

## 3. Hipótesis

### H1. El cerebro con AD coordina otros genes y otros procesos que el cerebro control

Los features que co-varían entre metilación, RNA y miRNA (el eje dominante de SGCCA) son distintos en AD y en control, y los de AD apuntan a procesos ya asociados a AD.

- **Se prueba con:** los features estables de las dos condiciones (Figura 1a) y el enriquecimiento de sus genes (A-F4). Jaccard de los features de cada función compartida, y Fisher sobre las categorías GOslim de las funciones exclusivas de cada condición (A-F5).
- **Categorías "de AD"** (inflamación e inmunidad, sinapsis, mitocondria, proteostasis…): se fijan antes de ver los resultados.
- **Apoyo:** `rgcca_bootstrap()` muestra que cada conjunto de features es estable dentro de su grupo.
- **La refuta:** que AD y control enriquezcan las mismas funciones, o que las exclusivas de AD no caigan en las categorías fijadas.

### H2. En AD se pierde la coordinación entre metilación y expresión

En la red de AD, una fracción menor de las relaciones conecta CpGs con genes: 518 de 2,711 aristas (19 %) en AD contra 1,386 de 4,095 (34 %) en control. Es la versión AD de la pregunta de Ochoa 2021 sobre qué capa gana o pierde peso en la enfermedad.

- **Se prueba con:** la proporción de aristas de cada tipo, AD contra control (A-C1), y por gen, la fracción de sus   vecinos que son CpGs (A-C2).
- **Apoyo:** si las aristas CpG–gen son sobre todo cis (A-V1), son relaciones regulatorias plausibles.
- **La refuta:** que la proporción de aristas CpG–gen, o la fracción de vecinos CpG por gen, no difiera entre condiciones.
- **Límite:** los nodos son distintos (limitación 2). Esto dice que el eje dominante de AD depende menos de la metilación, no que cada gen haya perdido su CpG.

### H3. Los procesos de AD tienen reguladores identificables: CpGs, miRNAs o factores de transcripción

Los genes de los procesos que caracterizan a AD están conectados en la red a CpGs, miRNAs o TFs que podrían
regularlos, más que genes de la red tomados al azar. Es la hipótesis de Ochoa 2021 aplicada a AD.

- **Se prueba con:**
  1. **Procesos:** los términos GO BP enriquecidos en los genes de RNA de AD (H1) y en las comunidades de AD (A-F1; por ejemplo, la comunidad 2, de respiración celular y membrana mitocondrial).
  2. **Genes del proceso:** los genes de la red anotados a ese término.
  3. **Reguladores:** sus vecinos directos que son CpGs o miRNAs, y sus vecinos gen–gen que son TFs (humantfs).
  4. **Perfil regulatorio** (A-R1): número y proporción de reguladores de cada tipo por proceso.
  5. **Nulo** (A-R2): conjuntos de genes al azar de la misma red, del mismo tamaño y con grado gen–gen parecido.
- **Apoyo:** cuántos de esos reguladores son conocidos (A-V1–A-V3).
- **La refuta:** que los genes de los procesos de AD no tengan más reguladores que genes al azar con el mismo grado.
- **Lo que da para el texto:** frases como "en AD, la respiración mitocondrial está ligada sobre todo a CpGs", con la subred del proceso como ejemplo (A-F2). Se hace igual en control para comparar perfiles, no aristas.

---

## 4. Preguntas de investigación

| | Pregunta | Figura |
|---|---|---|
| **Base** | **P1.** ¿Qué features de cada ómica co-varían entre capas en AD y en control? | Fig 1a |
| | **P2.** ¿Cómo está organizada cada red: qué capa forma el núcleo, qué features conectan capas (puentes) y qué módulos tiene? | Fig 1, Tabla 1 |
| **H1** | **P3.** ¿Cuántos features comparten AD y control? | Fig 1a |
| | **P4.** ¿Qué funciones enriquecen los genes de cada condición, cuáles son exclusivas de AD y caen en las categorías de AD? | Fig 2 |
| **H2** | **P5.** ¿Qué fracción de las relaciones de cada red conecta metilación con expresión? | Fig 3a |
| | **P6.** ¿Los genes de la red de AD tienen menos vecinos CpG que los de control? | Fig 3b |
| | **P7.** ¿Las CpGs se conectan con su propio gen (cis) o con genes lejanos (trans), y en qué región? | Fig 3c |
| **H3** | **P8.** ¿Qué reguladores (CpGs, miRNAs, TFs) tiene cada proceso de AD, y cuál domina? | Fig 4a |
| | **P9.** ¿Los procesos de AD tienen más reguladores que genes al azar con el mismo grado? | Fig 4b |
| | **P10.** ¿Cuántos de esos reguladores son interacciones conocidas? | Fig 4c |

---

## 5. Análisis

Origen de cada idea: **[O21]** Ochoa 2021, **[O23]** Ochoa 2023, **[TF]** ya existe en AD_TF_msex, **[nuevo]** no lo
hacen los papers de referencia.

### Base: descripción y topología

- `[x]` A-D1. Aristas y densidad por tipo de arista (`edgeTypes`). [O21] → Fig 1c
- `[x]` A-D2. Distribución de MI por tipo de arista (descriptivo). [O21] [O23] → Fig S2b
- `[x]` A-T1. Métricas globales de la red completa y de la capa de RNA: nodos, aristas, densidad, componentes,
  clustering, asortatividad, distancias, k-core, comunidades Leiden y modularidad. [TF] → Tabla 1
- `[x]` A-T2. Vecinos de cada nodo en cada capa (`nodeMetrics`). [O21] → insumo de A-C2
- `[x]` A-T3. Puentes entre capas: participación por capa y betweenness. [nuevo] → Fig 1e
- `[x]` A-T4. Distancia media entre capas. [O21] → Fig 1d
- `[x]` A-T5. Comunidades Leiden (resolución 1, semilla 2026). [TF] → Fig S3a, b
- `[x]` A-F1. ORA de GO BP por comunidad, genes de la capa de RNA (regla `community_enrichment`). [TF] → Fig S3c, d;
  insumo de H3
- `[x]` A-N1. Modelo nulo de topología: 1,000 redes con los mismos nodos, aristas por tipo y grado por tipo (regla
  `network_null`). [nuevo] → Fig S2c

### H1: función AD contra control

- `[ ]` A-F4. ORA de GO BP y KEGG de los genes de RNA de cada condición, con universo = los 15,045 genes del
  RNA-seq; las CpGs (mapeadas a su gen) por separado. [nuevo] → Fig 2a KEGG va al panel a; GO BP se calcula también porque
  las categorías GOslim (panel c) salen de términos GO.
- `[ ]` A-F5. Jaccard de los features de cada función compartida, y Fisher sobre las categorías GOslim de las
  funciones exclusivas, con las categorías de AD marcadas. [O23] → Fig 2b, 2c

### H2: peso de la metilación

- `[ ]` A-C1. Proporción de aristas de cada tipo, AD contra control (Fisher o χ²). Las aristas no son
  independientes: el p es orientativo; pesa el tamaño de la diferencia. [O21] → Fig 3a
- `[ ]` A-C2. Fracción de vecinos CpG de cada gen, AD contra control (Wilcoxon sobre `nodeMetrics`). [nuevo] → Fig 3b
- `[ ]` A-V1. CpG–gen: ¿la CpG está anotada al gen en el manifest del 450k? Cis/trans, región (promotor, cuerpo) y
  distancia al TSS. [O21] [O23] → Fig 3c; también apoyo de H3

### H3: reguladores de los procesos

- `[ ]` A-R1. Perfil regulatorio por proceso: vecinos CpG, miRNA y TF (humantfs) de los genes de cada proceso, en
  número y proporción. [O21] → Fig 4a
- `[ ]` A-R2. Nulo: 1,000 conjuntos de genes al azar de la misma red, del mismo tamaño y con grado gen–gen parecido;
  p empírico por tipo de regulador. [nuevo] → Fig 4b
- `[ ]` A-F2. Subred de primeros vecinos de un proceso de ejemplo. [O23] → Fig 4c
- `[ ]` A-V2. miRNA–gen: blancos validados en multiMiR (miRTarBase, TarBase). Hay que mapear los nombres de
  NanoString a IDs de miRBase. [O21] [O23] → Fig 4c
- `[ ]` A-V3. gen–gen: ¿uno de los dos es TF y el par está en TRRUST? [O21] [O23] → Fig 4c
- `[ ]` A-V4. Por tipo de arista, enriquecimiento de las aristas conocidas contra aristas al azar entre los mismos
  nodos. [nuevo] → Fig S4

### Sensibilidad

- `[ ]` A-S1. MI y número de aristas en función del n de muestras (para mostrar la limitación 1, no para
  corregirla). [TF] → Fig S5

---

## 6. Figuras y tablas

Main: Figura 1 y Tabla 1 (arquitectura, base de las tres hipótesis) y Figuras 2–4 (una por hipótesis). Lo técnico
va a suplementarias. La capa de genes se llama **RNA** en todas las figuras. Control y AD lado a lado. Scripts en
`workflow/scripts/plots/`, figuras en `results/plots/`.

### Figura 1. Arquitectura de las redes multicapa (P1, P2, P3) — programada

Script: [plot_figure1.R](../workflow/scripts/plots/plot_figure1.R) → `results/plots/Figura1_networks.{pdf,jpeg}`.
Tablas: regla `network_topology` (`results/04_network_topology/`). Solo nodos con aristas. Empieza por los features
que selecciona SGCCA (a) y sigue con la red (b–f), que cuenta lo mismo a varias escalas: núcleo de RNA, CpGs como
hojas y miRNAs como hubs de CpGs y puentes entre capas.

- `[x]` a. Features de SGCCA seleccionados solo en control, en ambas o solo en AD: una barra vertical apilada por capa
  (100 % = features de la capa seleccionados en al menos una condición); el número de compartidos (50, 7, 0) en
  negritas al lado del segmento gris. Va en la misma fila que b. (H1)
- `[x]` b. Las redes multicapa de control y AD (igraph + ggplot): color = capa, tamaño = grado; etiquetas en todos
  los miRNAs y en los 15 genes de mayor grado (símbolo). El título de cada red es solo la condición (los tamaños
  están en la Tabla 1); leyendas en vertical a la derecha. La leyenda de a va abajo, en horizontal y con círculos.
- `[x]` c. Esquema de capas: un círculo por capa (área = features con aristas); líneas entre capas y lazos dentro
  de cada capa con grosor = densidad (leyenda vertical a la derecha); el número de aristas escrito. CpG–CpG: lazo
  punteado sin número (se explica en el pie). (A-D1)
- `[x]` d. Distancia media entre los nodos de cada par de capas: matriz 3×3 por condición, con el valor escrito en
  cada celda y sin barra de color. (A-T4) RNA–RNA ~2.1–2.3 pasos; miRNA–RNA ~3.2–3.3; CpG–CpG ~4.4–4.7.
- `[x]` e. Puentes: participación entre capas contra grado; etiquetas en los 10 nodos de mayor betweenness. (A-T3)
  e y f van lado a lado en la última fila, cada uno en vertical (control arriba, AD abajo).
- `[x]` f. Hubs de cada capa: los 5 nodos con mayor PageRank en la red completa (una fila por capa, una columna por
  condición); en negritas
  (y con borde negro) los que también son puentes del panel e. En control: KIF6, miR-16, miR-627, miR-140-5p y
  ebv-miR-BART5; en AD: ARID1A y los 5 miRNAs (miR-744, miR-200a, miR-1260, miR-193b, miR-633).
- Las comunidades Leiden pasaron a la Figura S3a, b.
- La distribución de grado por capa pasó a la Figura S2a.
- `[ ]` Marcar los 2 miRNAs virales de control en el texto o en la figura.
- La comunidad de ejemplo dibujada se quitó (2026-11-26).

**Pie de figura (borrador, inglés):**

> **Figure 1. Multi-omic features and architecture of the multilayer networks of control and AD brains.**
> **a**, Stable features selected by SGCCA in control (71 samples) and in AD (102 samples) (bootstrap, 1,000
> resamples; selection frequency ≥ 0.8 and FDR < 0.05). Each bar is one layer; 100% is every feature of the layer
> selected in at least one condition, split into those selected only in control, in both conditions or only in AD.
> Numbers inside the bars and beside them (in both) are numbers of features.
> **b**, Multilayer network of each condition, inferred with ARACNe-AP from the selected CpG sites, RNAs and
> miRNAs together (mutual information threshold p = 10⁻⁸; consensus of 200 bootstraps); CpG–CpG edges were
> removed. Node colour, layer; node size, degree. All miRNAs and the 15 RNAs of highest degree are labelled (black
> outline).
> **c**, Edges within and between layers. Circle area is proportional to the features of the layer with at least
> one edge; line width is the density of the edges (edges / possible pairs) and the number is the number of edges.
> The dashed loop marks the CpG–CpG edges, which were removed.
> **d**, Mean shortest path (number of edges) between the nodes of each pair of layers.
> **e**, Participation of each node across layers, P = 1 − Σℓ (kℓ / k)², where kℓ is the number of neighbours in
> layer ℓ and k the degree (0, every neighbour in one layer; 0.67, neighbours evenly split across the three
> layers), against degree. The 10 nodes of highest betweenness of each network (bridges) are labelled.
> **f**, The five nodes of each layer with the highest PageRank in the whole network (hubs); hubs that are also
> bridges in **e** are in bold with a black outline.
> Panels **b**–**f** include only nodes with at least one edge.

Primeros resultados (2026-11-26): las dos redes son una sola componente; las CpGs son casi todas hojas (grado
mediano 1), los genes forman el núcleo y los miRNAs son hubs conectados sobre todo a CpGs (grado mediano 35 en AD,
25.5 en control) y los principales puentes. Leiden: 16 comunidades en control (modularidad 0.47) y 14 en AD (0.50).
100 % de los genes y miRNAs tienen aristas; de las CpGs, 16 % en AD y 28 % en control.

### Tabla 1. Topología global de las redes multicapa (P2) — programada

Regla `table_topology` ([table_topology.R](../workflow/scripts/table_topology.R)) →
`results/tables/Tabla1_topology.tsv`. Solo nodos con aristas. "RNA layer" es el subgrafo gen–gen.

| Métrica | Red completa – Control | Red completa – AD | Capa de RNA – Control | Capa de RNA – AD |
|---|---|---|---|---|
| Nodos | 1,425 | 907 | 205 | 207 |
| Aristas | 4,095 | 2,711 | 2,466 | 1,924 |
| Densidad | 0.004 | 0.007 | 0.118 | 0.090 |
| Componentes conexas | 1 | 1 | 1 | 1 |
| Grado mediano | 1 | 1 | 23 | 17 |
| Grado máximo | 52 | 46 | 52 | 44 |
| Coeficiente de clustering (global) | 0.19 | 0.22 | 0.28 | 0.28 |
| Asortatividad por grado | 0.10 | 0.00 | 0.20 | 0.18 |
| Camino más corto medio | 4.1 | 4.3 | 2.1 | 2.3 |
| Diámetro | 8 | 7 | 5 | 5 |
| k-core máximo | 16 | 13 | 16 | 13 |
| Comunidades Leiden | 16 | 14 | 4 | 5 |
| Modularidad | 0.47 | 0.50 | 0.29 | 0.34 |

Cómo leerla: las dos redes son una sola componente y modulares (modularidad ~0.5). El grado mediano de 1 en la red
completa viene de las CpGs, que son mayoría y casi todas hojas. La capa de RNA es ~20 veces más densa, con caminos
de ~2 pasos: es el núcleo de la red.

### Figura 2. Función del eje multiómico en AD y en control (H1: P4)

- `[ ]` a. Términos KEGG enriquecidos en los genes de RNA de cada condición: compartidos y exclusivos. (A-F4)
- `[ ]` b. Jaccard de los features de las funciones compartidas. (A-F5)
- `[ ]` c. Categorías GOslim de las funciones exclusivas de cada condición, con las categorías de AD marcadas, dibujadas
  como red: términos exclusivos unidos por los genes que comparten, agrupados por categoría GOslim. (A-F5)

### Figura 3. Peso de la metilación en AD y en control (H2: P5, P6, P7)

- `[ ]` a. Proporción de aristas de cada tipo por condición. (A-C1)
- `[ ]` b. Fracción de vecinos CpG por gen, AD contra control. (A-C2)
- `[ ]` c. Aristas CpG–gen: cis contra trans, región y distancia al TSS. (A-V1)

### Figura 4. Reguladores de los procesos de AD (H3: P8, P9, P10)

- `[ ]` a. Perfil regulatorio por proceso: proporción de reguladores CpG, miRNA y TF (como la Figura 3 de Ochoa
  2021). (A-R1)
- `[ ]` b. Reguladores observados contra el nulo, por proceso. (A-R2)
- `[ ]` c. Subred de un proceso de ejemplo, con los reguladores conocidos marcados. (A-F2, A-V1–A-V3)

### Suplementarias

- S1. Enriquecimiento GO BP y KEGG de los features de SGCCA (3.4). *La hace alguien más, fuera de este
  workflow.* Limitación: ~3,000 de ~3,200 genes vienen de anotar CpGs (sesgo del 450k) y no hay universo definido;
  por eso H1 usa A-F4.
- `[x]` S2. Topología complementaria. [plot_figure_s2.R](../workflow/scripts/plots/plot_figure_s2.R) →
  `results/plots/FiguraS2_topology.{pdf,jpeg}`.
  - a. Distribución de grado por capa, P(grado ≥ k), log–log (antes Figura 1d).
  - b. MI por tipo de arista (violines; puntos para los tipos con < 20 aristas). (A-D2)
  - c. Modelo nulo de topología: clustering, asortatividad, camino medio y modularidad de la red real contra 1,000
    redes al azar (z y p empírico). (A-N1) Prueba con 100 redes: z de modularidad ~30 y de clustering ~60 en las dos
    condiciones.

  **Pie de figura (borrador, inglés):**

  > **Supplementary Figure S2. Degree, edge strength and non-random structure of the multilayer networks.**
  > **a**, Degree distribution of each layer in the network of each condition, as the fraction of nodes with degree
  > ≥ k (log–log).
  > **b**, Mutual information (ARACNe-AP) of the edges of each type. Violins show the types with at least 20 edges
  > (black point, median); the types with fewer edges (RNA–miRNA, miRNA–miRNA) are shown as individual edges. The
  > number of samples differs between conditions (71 control, 102 AD), so mutual information is compared between
  > edge types within a condition, not between conditions.
  > **c**, Real networks against 1,000 random networks per condition with the same nodes, the same number of edges
  > of each type and the same degree of every node within each edge type (each edge type rewired separately by edge
  > switching, so no CpG–CpG edges appear). Histograms, random networks; vertical line, real network; z, (real −
  > mean of random) / s.d. of random. Global clustering coefficient, degree assortativity, mean shortest path and
  > Leiden modularity (resolution 1).
  > All panels include only nodes with at least one edge.
- `[x]` S3. Comunidades Leiden. [plot_figure_s3.R](../workflow/scripts/plots/plot_figure_s3.R) →
  `results/plots/FiguraS3_communities.{pdf,jpeg}`.
  - a, b. Nodos de cada capa en cada comunidad de control (a) y AD (b) (antes Figura 1g). (A-T5)
  - c, d. Red de las comunidades de control (c) y AD (d): una dona por comunidad (área = nodos; anillo = proporción de
    CpGs, RNA y miRNAs; centro oscuro si hay un término GO BP enriquecido en sus genes); líneas = aristas entre
    comunidades; etiqueta = término más significativo. (A-F1)

  **Pie de figura (borrador, inglés):**

  > **Supplementary Figure S3. Leiden communities of the multilayer networks and their function.**
  > **a**, **b**, Number of nodes of each layer in every Leiden community (modularity, resolution 1) of the control
  > (**a**) and AD (**b**) networks; communities are numbered by size (C1, largest).
  > **c**, **d**, Network of the communities of the control (**c**) and AD (**d**) networks. Each donut is a
  > community; its area is proportional to the number of nodes in the community, and the ring shows the proportion
  > of CpG sites (green), RNAs (orange) and miRNAs (pink). Lines join communities connected by at least one edge;
  > line width is proportional to the number of edges between them, and the layout (Fruchterman–Reingold, weighted
  > by the number of edges) places the most connected communities close together. The genes (RNA layer) of each
  > community with at least 10 genes were tested for over-representation of GO biological processes (clusterProfiler;
  > Benjamini–Hochberg adjusted p < 0.05; background, all genes annotated in GO). Communities with at least one
  > enriched term have a dark centre and are labelled with their most significant term; communities without enriched
  > terms have a white centre. The term of AD community C3 ("insemination") is driven by only two genes, TAC1
  > (substance P) and its receptor TACR1, which GO annotates to reproductive processes; in the brain they indicate
  > tachykinin signalling.
  > All panels include only nodes with at least one edge.
- `[ ]` S4. Aristas conocidas por tipo contra el nulo. (A-V4)
- `[ ]` S5. Aristas y MI en función de n. (A-S1)
- `[ ]` S6. QC de cada ómica (scripts 2.x), y tuning y estabilidad de SGCCA (3.2, 3.4).

---

## 7. Estructura del manuscrito

- **Introducción:** regulación multiómica en AD; por qué redes de MI multicapa (Ochoa 2021, 2023); la pregunta
  central y H1–H3.
- **Métodos:** cohorte y preprocesamiento; SGCCA y estabilidad; ARACNe-AP y filtro CpG–CpG; topología y comunidades;
  análisis de H1–H3; validación con bases de datos.
- **Resultados:**
  1. Features que co-varían entre capas en AD y en control (P1) → Fig 1a, S1
  2. Arquitectura de las redes: núcleo de RNA, CpGs como hojas, miRNAs como puentes (P2) → Fig 1, Tabla 1, S2, S3
  3. AD coordina otros genes y procesos (H1) → Fig 2
  4. AD pierde coordinación entre metilación y expresión (H2) → Fig 3
  5. Los procesos de AD tienen reguladores identificables (H3) → Fig 4
- **Discusión:** qué capa pierde o gana peso en AD y qué procesos regula; comparación con cáncer (Ochoa 2021);
  limitaciones 1–4.

---

## 8. Flujo metodológico

```
HECHO                                                        POR HACER
─────                                                        ─────────
F1 Datos ─► F2 Preprocesamiento ─► F3 SGCCA ─► F4 Redes ─► F5 Arquitectura ─┬─► F6 H2 (Fig 3)
   (a mano)    (a mano)              (a mano)    (Snakemake)  (Snakemake)    ├─► F7 H1 (Fig 2) ─┐
                                                                             │                  ▼
                                                                             └────────────► F8 H3 (Fig 4)
                                                                                    F9 Suplementarias
```

Las fases 1–3 son los scripts de `workflow/scripts/` que se corren a mano. Desde la fase 4 todo va en
`workflow/Snakefile`. Los nombres de reglas y carpetas de las fases 6–8 son una propuesta.

### Hecho

**F1. Datos** — [1.2_Filter_metadata.R](../workflow/scripts/1.2_Filter_metadata.R)
- Sujetos de ROSMAP con las 3 ómicas y diagnóstico AD o control → **173 sujetos (102 AD, 71 control)**.

**F2. Preprocesamiento** — scripts 2.1–2.7
- Metilación 450k (2.1–2.3): QA, QC, corrección de batch y SVA, M-values → 341,452 CpGs.
- RNA-seq (2.4–2.6): QA, CPM, sesgo de GC, TMM, corrección de batch → 15,045 genes.
- miRNA NanoString (2.7): QA → 309 miRNAs.

**F3. SGCCA** — scripts 3.1–3.4
- 3.1: matrices de los 173 sujetos, una por ómica.
- 3.2: tuning de `sparsity` (500 permutaciones) y de `ncomp` (50 permutaciones) sobre los 173 sujetos; diseño con
  las 3 capas conectadas.
- 3.3: separar AD y control.
- 3.4: un ajuste por condición con los mismos parámetros (`ncomp = 1`); `rgcca_bootstrap()` con 1,000 remuestreos;
  features estables = frecuencia ≥ 0.8 y FDR < 0.05; enriquecimiento GO/KEGG (Figura S1).
- Salida: 6 tablas `<capa>_<condición>_data_networks.tsv` → `resources/sgcca/`.

**F4. Redes multicapa** — Snakemake
- `combine_layers` → `aracne_regulators` → `install_aracne`, `aracne_threshold` (p = 1E-8), `aracne_bootstrap`
  (200), `aracne_consolidate` → `filter_edges` (quita CpG–CpG) → `gene_symbols`, `annotate_networks` →
  `complete_nodes`.
- Salida: `results/03_multilayer_network/` (`multiomicsNet_*`, `edgeTypes_*`, `multiomicsNetNamed_*`, `nodes_*`).

**F5. Arquitectura** — Snakemake
- `network_topology` (métricas globales, por capa, por par de capas y por nodo; Leiden) →
  `results/04_network_topology/`.
- `network_null` (1,000 redes al azar por tipo de arista), `community_enrichment` (GO BP por comunidad) →
  `results/05_communities/`.
- `table_topology` → Tabla 1. `plot_figure1`, `plot_networks`, `plot_figure_s2`, `plot_figure_s3`.

### Por hacer

**F6. H2: peso de la metilación** → Figura 3
1. `[ ]` Regla `edge_type_proportions` (A-C1): proporción de aristas por tipo en cada red y prueba de Fisher o χ²
   para CpG–RNA contra el resto. Entra: `edgeTypes_{AD,control}.tsv`.
2. `[ ]` Regla `cpg_neighbors` (A-C2): para cada gen, vecinos CpG / grado; Wilcoxon AD contra control. Entra:
   `nodeMetrics_{AD,control}.tsv`.
3. `[ ]` Regla `cpg_gene_cis` (A-V1): anotar cada arista CpG–gen con el manifest del 450k
   (`IlluminaHumanMethylation450kanno.ilmn12.hg19`): cis o trans, región (TSS1500, TSS200, 5'UTR, 1st exon, cuerpo,
   3'UTR) y distancia al TSS; comparar la fracción cis contra pares CpG–gen al azar entre los mismos nodos. Entra:
   `multiomicsNetNamed_*`.
4. `[ ]` Regla `plot_figure3`.
- Salida propuesta: `results/06_H2_methylation/`.

**F7. H1: función AD contra control** → Figura 2
1. `[ ]` Fijar las categorías "de AD" en `resources/ad_categories.tsv` (categoría GOslim → etiqueta de AD) **antes**
   de correr el enriquecimiento.
2. `[ ]` Exportar el universo: los 15,045 genes del RNA-seq (de 2.6/3.1) → `resources/universe/rnaseq_genes.txt`.
3. `[ ]` Regla `function_enrichment` (A-F4): ORA de GO BP y KEGG de los genes de RNA de cada condición, con ese
   universo; las CpGs mapeadas a su gen, aparte.
4. `[ ]` Regla `function_comparison` (A-F5): funciones compartidas y exclusivas; Jaccard de los features de cada
   función compartida; Fisher de cada categoría GOslim en las funciones exclusivas.
5. `[ ]` Regla `plot_figure2`.
- Salida propuesta: `results/07_H1_function/`.

**F8. H3: reguladores de los procesos** → Figura 4 (necesita F7 y A-F1)
1. `[ ]` Bajar la lista de TFs humanos (humantfs, Lambert et al. 2018) → `resources/tfs/`.
2. `[ ]` Regla `regulatory_profile` (A-R1): por proceso (de A-F4 y de A-F1), sus genes en la red y sus vecinos CpG,
   miRNA y TF; número y proporción de cada tipo.
3. `[ ]` Regla `regulatory_null` (A-R2): 1,000 conjuntos de genes al azar del mismo tamaño y con grado gen–gen
   parecido (por bins de grado); p empírico por proceso y tipo de regulador; FDR entre procesos.
4. `[ ]` Regla `known_interactions` (A-V2, A-V3): blancos de miRNA en multiMiR (con los nombres de NanoString
   mapeados a miRBase) y pares TF–gen en TRRUST; junto con A-V1, marca los reguladores conocidos.
5. `[ ]` Regla `plot_figure4`: perfiles, observado contra nulo y subred de un proceso de ejemplo (A-F2).
- Salida propuesta: `results/08_H3_regulators/`.

**F9. Suplementarias**
- `[ ]` S4 (A-V4): aristas conocidas por tipo contra aristas al azar entre los mismos nodos. Reusa F8.4.
- `[ ]` S5 (A-S1): submuestrear AD a varios n, correr ARACNe-AP y graficar aristas y MI contra n. Es lo más caro:
  una corrida de ARACNe-AP por punto.
- `[ ]` S6: juntar las figuras de QC (2.x) y de tuning y estabilidad (3.2, 3.4).

---

## 9. Guía de figuras

### Convenciones (todas las figuras; definidas en [theme_pub.R](../workflow/scripts/plots/theme_pub.R))

- Tamaño: ancho doble columna de Nature (183 mm), alto ≤ 247 mm; PDF vectorial y JPEG a 600 dpi.
- Condiciones: control a la izquierda o arriba, AD a la derecha o abajo. Control en azul (`#3C5488`), AD en rojo
  (`#E64B35`); "en ambas" en gris.
- Capas: "CpG sites" verde (`#009E73`), "RNA" naranja (`#E69F00`), "miRNAs" rosa (`#CC79A7`). Ningún color significa
  dos cosas.
- Genes con su símbolo; CpGs y miRNAs con su ID.
- Las pruebas estadísticas AD contra control solo aparecen en las Figuras 2–4.

### Cómo se lee el paper en figuras

| Figura | Mensaje (lo que el lector debe llevarse) | Responde | Estado |
|---|---|---|---|
| 1 | Las dos redes tienen la misma arquitectura: un núcleo de RNA, CpGs como hojas, miRNAs como puentes y módulos claros; pero los features casi no se comparten. | P1, P2, P3 | `[x]` |
| Tabla 1 | Las dos redes son una sola componente, modulares (~0.5), y la capa de RNA es ~20 veces más densa que la red completa. | P2 | `[x]` |
| 2 | AD coordina otras funciones que control, y las suyas caen en procesos de AD. | H1 (P4) | `[ ]` |
| 3 | En AD, la metilación pesa menos en la red: menos aristas CpG–RNA y menos vecinos CpG por gen, aunque AD tiene más muestras. | H2 (P5–P7) | `[ ]` |
| 4 | Cada proceso de AD tiene un perfil de reguladores (metilación, miRNA o TFs), más del esperado por azar, y algunos son conocidos. | H3 (P8–P10) | `[ ]` |

Los mensajes de las Figuras 2–4 son los resultados esperados si se sostienen las hipótesis. Si una hipótesis se
refuta, la figura se queda y el mensaje se reescribe.

### Figura 2. Función del eje multiómico (H1)

| Panel | Qué muestra | Cómo se dibuja | Entrada |
|---|---|---|---|
| a | Términos KEGG enriquecidos en cada condición, compartidos y exclusivos | Puntos término × condición; color = solo control / ambas / solo AD; tamaño = número de genes; ordenados por grupo y p | A-F4 |
| b | Qué tanto se parecen los features de las funciones compartidas | Barras horizontales de Jaccard por función compartida | A-F5 |
| c | En qué categorías caen las funciones exclusivas | Red: un nodo por término GO exclusivo (tamaño = genes; color = solo control / solo AD); aristas = genes compartidos entre términos (Jaccard ≥ 0.2); los términos agrupados y rotulados por categoría GOslim; las categorías de AD con un halo; odds ratio y p de Fisher por categoría en la leyenda | A-F5 |

### Figura 3. Peso de la metilación (H2)

| Panel | Qué muestra | Cómo se dibuja | Entrada |
|---|---|---|---|
| a | Cómo se reparten las aristas entre tipos | Barras apiladas al 100 % por condición; CpG–RNA resaltado; p de la prueba de proporciones | A-C1 |
| b | Cuánto depende cada gen de la metilación | Violín + caja de la fracción de vecinos CpG por gen, control contra AD; p de Wilcoxon | A-C2 |
| c | Si las aristas CpG–RNA son regulación plausible | Barras apiladas cis/trans y región por condición; la línea punteada marca la fracción cis esperada al azar | A-V1 |

### Figura 4. Reguladores de los procesos de AD (H3)

| Panel | Qué muestra | Cómo se dibuja | Entrada |
|---|---|---|---|
| a | Qué tipo de regulador domina cada proceso | Barras apiladas al 100 % por proceso (filas): CpG, miRNA y TF; colores de capa (TF en un naranja más oscuro que RNA) | A-R1 |
| b | Si el proceso tiene más reguladores que el azar | Por proceso y tipo: punto = observado, barra gris = intervalo del 95 % del nulo; asterisco si FDR < 0.05 | A-R2 |
| c | Un ejemplo concreto | Subred del proceso más significativo (con `network_drawing.R`): sus genes y reguladores; los reguladores conocidos con borde grueso | A-F2, A-V1–A-V3 |

---

## Decisiones tomadas

| Fecha | Decisión |
|---|---|
| 2026-11-24 | Una red multicapa por condición: las 3 capas en una sola matriz de ARACNe-AP, todos los features como reguladores. |
| 2026-11-24 | Después de ARACNe-AP se quitan solo las aristas CpG–CpG (como Ochoa 2021 y 2023). |
| 2026-11-24 | El n se queda como está (102 AD, 71 control). |
| 2026-11-24 | 200 bootstraps por red. |
| 2026-11-24 | Los miRNAs virales de control se quedan en la red. |
| 2026-11-25 | El efecto de la DPI sobre las aristas CpG–gen no entra en el paper. |
| 2026-11-26 | Topología en tres niveles (red completa, capa de RNA, entre capas), más comunidades Leiden; solo nodos con aristas. |
| 2026-11-26 | La capa de genes se llama "RNA" en todas las figuras. |
| 2026-11-26 | SGCCA se queda por separado en cada condición, como en Ochoa 2023. AD y control se comparan por función y por proporciones, no arista por arista. |
| 2026-11-26 | Hipótesis del paper: H1 (AD coordina otros genes y procesos), H2 (AD pierde coordinación metilación–expresión), H3 (los procesos de AD tienen reguladores identificables). Objetivos, preguntas, análisis y figuras alineados con ellas. |
| 2026-11-26 | Hubs y comunidades pasan a la Figura 1 (f, g; los compartidos a h); se quita la comunidad de ejemplo; el GO por comunidad se une a la figura de H1 como panel d. Sin la Figura 2 anterior, las figuras de las hipótesis pasan a ser 2 (H1), 3 (H2) y 4 (H3). |
| 2026-11-26 | Figura 1: el panel de features compartidos y exclusivos pasa a ser el a (P1 va primero en Resultados); los demás bajan una letra: b redes, c esquema de capas, d distancias, e grado, f puentes, g hubs, h comunidades. |
| 2026-11-26 | Figura 1g = hubs de cada capa (PageRank en la red completa), con los que también son puentes (1f) en negritas. La figura del GO por comunidad no se hace: A-F1 queda como tabla para H3. Figura 2 (H1) = a KEGG, b Jaccard, c GOslim como red. |
| 2026-11-26 | Figura 1: d = distribución de grado, e = puentes, f = distancias entre capas (antes d, e, f = distancias, grado, puentes). Pie de figura en borrador. |
| 2026-11-27 | La distribución de grado sale de la Figura 1 y es la nueva Figura S2; la S2 anterior (MI y modelo nulo) pasa a S3 y las siguientes se recorren (S4–S6). Figura 1: a compartidos, b redes, c esquema de capas, d distancias, e puentes, f hubs, g comunidades; e, f y g en filas completas. |
| 2026-11-27 | Las Figuras S1 y S2 las hace alguien más (sus reglas salen del workflow). La distribución de grado va en la S3 (a), con la MI (b) y el modelo nulo (c): `FiguraS3_topology`. |
| 2026-11-27 | Las comunidades Leiden salen de la Figura 1 (queda a–f) y van a la nueva Figura S4 con la red de comunidades (a control, b AD) y su composición por capa (c). Las suplementarias planeadas se recorren (S5–S7). |
| 2026-11-27 | Figura S4: a = barras de las comunidades, b = red de comunidades de control, c = de AD. |
| 2026-11-27 | Figura S4 en cuatro paneles: a, b barras de las comunidades de control y AD; c, d sus redes de comunidades. Pie con la nota de TAC1/TACR1. |
| 2026-11-27 | Renumeración de suplementarias: topología (grado, MI, nulo) = S2; comunidades = S3; planeadas S4–S6. S1 la hace alguien más. |
