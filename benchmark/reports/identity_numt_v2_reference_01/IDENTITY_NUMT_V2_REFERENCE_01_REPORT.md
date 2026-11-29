# Identity/NUMT v2 — Référence opérationnelle indépendante

La référence post-base-calling version 01 est gelée avant ouverture des prédictions. Elle contient **46 classes ponctuelles et cinq statuts partiels sur 51 reads**. Le cœur test contient **20 classes ponctuelles sur 20 reads dans les 12 blocs prévus**. Onze reads sont `nuclear_only_detected` et neuf `nuclear_preferred`. Le domaine est celui de nouveaux contextes NUMT nucléaires, conditionnellement aux références fixes et aux régions MT-CYB et D-loop. La provenance de construction est conservée comme description et les 10 fixtures restent réservées à la conformité logicielle.

## Entrées et recherches exécutées

Les hashes de construction ont été comparés aux fichiers utilisés. Les 51 IDs, longueurs, empreintes de séquence et qualités du FASTQ, limites déclarées du trimming et séquences retenues concordent. Le FASTA contient les 50 fragments non vides. La règle de longueur résout `D:L99` (99 pb), `D:Q_BORDS` (88 pb), `D:DEL3_FRONTIERE` (98 pb) et `D:Q_GLOBAL` (vide). Les 47 autres lignes correspondent à 44 queries canoniques après déduplication et reverse-complement. Les bras restent séparés et l’orientation relative au fragment retenu est enregistrée. Les fichiers d’entrée et leurs empreintes sont inventoriés dans [le manifeste de gel](freeze_manifest.json).

| Compartiment | Exécution et périmètre | Trace |
|---|---|---|
| Mitochondrial | BLAST+ 2.12.0+ sur rCRS NC_012920.1 complète (16 569 bases), doublée pour couvrir l’origine. Deux orientations. Contre-recherche DP par tuiles avec profils local et, pour les fragments de 200 pb au plus, semi-global query. Vérification des chemins projetés et des cas circulaires. | 44 queries achevées, 4 108 HSP BLAST. Contre-recherche par tuiles lancée pour 35 queries après les bornes C1-P et le contrôle des bases résolues. |
| Nucléaire | BLAST+ sur GRCh38.p14 primaire nucléaire, GCF_000001405.40, 190 séquences pour 3 099 441 038 bases, dont aucun enregistrement rCRS. Base BLAST v4 unique. Contre-recherche LAST 1260 sur 899 fenêtres MAF et parentales avec marge de 140 pb et fusion des intervalles qui se recouvrent. | 44 queries achevées, 79 093 HSP BLAST et 25 016 chemins LAST. |
| Chemins indépendants des recherches par graines | 52 chemins parentaux et 30 projections MAF proposés comme candidats. Vérification des consommations et des bases des fragments et des références. Un parent exact peut établir une présence. | Archive de 23 331 chemins vérifiés de support ou d’ancrage, dont 106 référencés directement dans les adjudications. |

BLAST a utilisé `blastn`, graines de 7 bases, récompense 1, mismatch −1, pénalités de gap 2 et 1, DUST et masquage doux désactivés, E-value 100 et deux brins. Le cap de 500 cibles dépasse le nombre de séquences nucléaires. Aucun cap explicite de HSP par cible n’a été ajouté. Une première passe diagnostique à un brin omettait des orientations parentales attendues. La passe conservée utilise les deux brins avec la même base. LAST utilisait le schéma de graines `YASS`, `-R00 -u0 -m1000 -r2 -q1 -a4 -b1 -e55 -D1e4`. Le cap de graines et la restriction aux fenêtres bornent sa couverture. Pour la DP de découverte, au plus huit chemins optimaux par tuile et profil sont conservés. Les 35 queries DP ont atteint ce cap sur au moins une tuile. Les certificats d’absence ci-dessous reposent sur des bornes exactes et un état DP exhaustif dans leur domaine. Les versions, commandes exactes, complétions par query, hashes de sorties intermédiaires et paramètres sont dans [les preuves machine](search_evidence.json). [Manuel des options BLAST+](https://www.ncbi.nlm.nih.gov/sites/books/NBK279684/table/appendices.T.blastn_application_options/)

### Caractérisation ciblée

Les six sentinelles hors évaluation vérifient des loci connus. Les nombres indiquent les loci attendus retrouvés avec un chemin qualifié après reconstruction. Pour BLAST et LAST, le recadrage de leurs propres HSP est autorisé. La vérification DP réutilise les profils locaux et semi-global employés sur rCRS.

| Sentinelle | Loci attendus | BLAST | LAST | DP |
|---|---:|---:|---:|---:|
| Support 100 pb dans 300 pb | 1 | 1 | 1 | 1 |
| 80 % avec substitutions groupées, témoin S32 = 0 | 1 | 0 | 0 | 1 |
| 80 % avec substitutions périodiques, témoin S32 = 0 | 1 | 0 | 0 | 1 |
| Indel avec témoin S32 = −4 | 1 | 1 | 1 | 1 |
| Bases ambiguës | 1 | 1 | 1 | 1 |
| Locus répété, orientation inverse | 3 | 3 | 3 | 3 |

Les deux chemins à 80 % montrent une limite de découverte ou d’extension des heuristiques. Une complétion BLAST et LAST seule n’a fondé aucune absence. Si une absence nécessaire dépendait d’une recherche nucléaire insuffisamment caractérisée, le résultat serait `UNKNOWN_SEARCH`. Les 46 reads de longueur interprétable avec au moins 100 bases ACGT résolues ont chacun un chemin nucléaire qualifié vérifié. Les quatre sentinelles supplémentaires du calcul DP exact ont chacune récupéré un chemin C1-P sur leur cible entière et démontré l’impossibilité de 100 paires résolues dans un sous-intervalle de 99 bases. Les marges inclusives de décision ont aussi été vérifiées sur des exemples analytiques dans [freeze.py](../../scripts/identity_numt_v2_reference/freeze.py).

## Décisions et preuves

Les compteurs sont recalculés colonne par colonne. `P=M+X`, `T=P+A+K_i+K_d`, `I=M/T`, `B=P+A+K_i`, `C=B/L`. C1-P exige `L≥100, P≥100, 5M≥4T` et C0 est rapporté séparément avec `B≥100, 2B≥L, 5M≥4T, L≥100`. Les clips restent dans `L`. Les gaps sont reconstruits et facturés par runs maximaux I ou D. S32 applique `2M−8X−A−Σ min(12+2k,32+k)`. Les scores natifs guident la découverte sans intervenir dans les comparaisons. Les chemins locaux et les chemins semi-globaux recadrés sont comptés dans le même cadre à clips libres. Les chemins complets admissibles des producteurs et les meilleurs sous-chemins contigus qualifiés sont conservés. Les meilleurs chemins qualifiés par S32 et leurs ex æquo vérifiés entrent dans la comparaison à marges G1. Les coordonnées de l’archive sont 0-based demi-ouvertes dans la query canonique. Les cibles rCRS sont déroulées à partir d’un début modulo 16 569, avec au plus un tour et sans addition de HSP incompatibles.

**Absences certifiées.** Pour tout chemin C1-P, `5M−4T ≥ 0` et `P ≥ 100`. Une DP locale sur rCRS doublée dans les deux orientations maximise `100(5M−4T)+aP`. Un maximum sous `100a` exclut tout chemin qualifié. Cette borne résout huit queries. Pour les six autres cas ciblés, des tuiles de pas 128 avec prolongement droit de `⌊5L/4⌋` couvrent les deux orientations. En effet `T≤⌊5L/4⌋` pour tout chemin qualifié. Dans les 24 tuiles résiduelles, une DP maximise `5M−4T` avec un état `P` saturé à 100. Les maxima y sont tous strictement négatifs. Le domaine certifié est celui des chemins C1-P dans rCRS circulaire avec les compteurs G1, indépendant des scores natifs de recherche. Pour `D:N1`, 99 bases ACGT sur 100 suffisent à exclure $P\ge100$ dans les deux compartiments et deux ancrages exclusifs de 50. `unmapped_both` désigne ici l’absence de support C1-P, compatible avec des alignements observables.

**Préférence dans le cœur test.** Les neuf comparaisons ont un témoin nucléaire C1-P et un témoin mitochondrial C1-P. Une seconde borne entière sur les deux orientations de rCRS exclut tout chemin avec `P≥100` et une identité d’au moins 0,93 ou 0,98, selon la query. Du côté nucléaire, si `s` est le S32 du témoin, tout meilleur chemin vérifie `S32≥s`, `S32≤3M−T` et `S32≤2M`. Avec `M≤L`, on obtient `I≥L/(3L−s)` et `C≥s/(2L)`. Les neuf cas satisfont dès lors la préférence nucléaire exclusive hors proximité, même en présence d’un autre meilleur chemin. Les valeurs exactes figurent dans l’onglet « Invariance cœur test ». Pour les comparaisons secondaires, l’invariance est calculée sur les chemins pertinents vérifiés dans le domaine de recherche déclaré. Les caps et les chemins non découverts limitent la généralisation de ces comparaisons.

**Structure.** Les ancrages retenus ont une identité d’au moins 0,80. Une paire témoin du noyau nécessite au moins 50 positions appariées ACGT exclusives par segment et au plus 10 pb de recouvrement query. Les structures simples ponctuelles ont un chemin vérifié de bout en bout ou, pour le cas à 99 bases ACGT disponibles, une preuve d’impossibilité de deux contributions exclusives. Les indels courts et les traversées confirmées de l’origine sont représentés dans des chemins continus, dont `M2:INS_CERCLE` par `130=2I120=`. Un témoin à deux ancrages laisse la nécessité topologique ouverte tant qu’une explication simple pertinente reste possible. Les alternatives et supports sont accessibles dans [le classeur de preuves](IDENTITY_NUMT_V2_REFERENCE_EVIDENCE.xlsx).

## Couverture et limites de l’évaluation

| Panneau | Reads | Ponctuels | Partiels | Couverture ponctuelle |
|---|---:|---:|---:|---:|
| Cœur développement | 6 | 6 | 0 | 100 % |
| Cœur test | 20 | 20 | 0 | 100 % |
| Contrôles mitochondriaux fixes | 6 | 6 | 0 | 100 % |
| Défis de contexte développement | 2 | 1 | 1 | 50 % |
| Défis fixes | 3 | 3 | 0 | 100 % |
| Défis de contexte test | 14 | 10 | 4 | 71,4 % |
| Total | 51 | 46 | 5 | 90,2 % |

La couverture moyenne est de 100 % dans les 12 blocs du cœur test et dans les quatre blocs du développement. Au cœur test, 7 blocs portent au moins un `nuclear_only_detected` et 5 portent au moins un `nuclear_preferred`. Les 33 contrastes appariés distincts comprennent 28 paires à deux classes ponctuelles, dont les huit contrastes internes au cœur test. Il y a zéro entrée invalide et zéro cas complètement non adjudicable. [Classes, blocs et contrastes](IDENTITY_NUMT_V2_REFERENCE_LABELS.xlsx)

| Classe | Total ponctuel | Cœur test |
|---|---:|---:|
| `nuclear_preferred` | 18 | 9 |
| `nuclear_only_detected` | 14 | 11 |
| `mitochondrial_preferred` | 8 | 0 |
| `too_short_to_interpret` | 4 | 0 |
| `unmapped_both` | 1 | 0 |
| `uncertain` | 1 | 0 |
| `mt_only_detected` | 0 | 0 |
| `competitive_mt_nuclear` | 0 | 0 |
| `complex_alignment` | 0 | 0 |

Les états de support comprennent 32 doubles supports, 14 supports nucléaires avec négativité mt certifiée, un double négatif certifié et quatre lectures résolues par longueur. Les six contrôles mt ont deux supports et une préférence mt. Les statuts partiels concernent cinq défis. `D:CHIMERE` et `D:CHIM_NUC_MT` admettent `complex_alignment` ou `competitive_mt_nuclear`. `D:CHIM_CERCLE_RC`, `D:CHIM_MT40` et `D:Q_ANCRAGE` admettent `complex_alignment` ou `nuclear_preferred`. Les deux ancrages sont vérifiés et les explications simples pertinentes restent insuffisamment résolues. Aucune de ces indécisions ne touche le cœur test. Aucun arbitrage humain supplémentaire n’est requis pour son évaluation.

L’analyse primaire évaluera l’accord conditionnel avec les deux classes représentées au cœur test, pondéré par bloc et accompagné de sa couverture. Les résultats secondaires décriront les contrôles fixes, contrastes et défis. Le plan fixe les dénominateurs, la gestion des échecs et la convention F1 NA. La portée exclut la généralisation à tous les NUMTs, la performance clinique, une sensibilité de provenance et l’évaluation des neuf classes sur le seul cœur test. [Plan fixé avant prédictions](ANALYSIS_PLAN.md)

## Reproduction et passage à G3

Depuis la racine, dans un environnement avec Python 3.11, Biopython 1.88, openpyxl 3.1.5, BLAST+ 2.12.0+, LAST 1260 et g++ 11 avec OpenMP, utiliser deux dossiers de travail neufs. Pour répéter le gel dans ce dossier de reproduction, y copier ce rapport et le plan inchangés avant `freeze.py`. Les deux sélections de queries reprennent les identifiants canoniques du manifeste source. La première concerne les cas restant indécis après recherche et borne globale. La deuxième vérifie les comparaisons nucléaires du cœur test. 

```bash
export PYTHONDONTWRITEBYTECODE=1
s=benchmark/scripts/identity_numt_v2_reference
w=/tmp/idnumt-v2-ref01-work
out=/tmp/idnumt-v2-ref01-results
mkdir -p "$w" "$out"
python "$s/inputs.py" "$w"
blastn -version > "$w/blast.version"
lastal -V > "$w/last.version"
bash "$s/search.sh" "$w" all
g++ -std=c++17 -O3 -fopenmp "$s/mt_bound.cpp" -o "$w/mt_bound"
g++ -std=c++17 -O3 -fopenmp "$s/mt_exact.cpp" -o "$w/mt_exact"
OMP_NUM_THREADS=5 "$w/mt_bound" "$w/queries.fasta" "$w/mt_double.fasta" > "$w/mt_bound.tsv"
awk '/^>/{keep=$0 ~ /^>Q(002|008|010|018|025|026)$/} keep' "$w/queries.fasta" > "$w/mt_followup_queries.fasta"
OMP_NUM_THREADS=6 "$w/mt_bound" "$w/mt_followup_queries.fasta" "$w/mt_double.fasta" --tile > "$w/mt_followup.tsv"
OMP_NUM_THREADS=5 "$w/mt_exact" "$w/mt_followup_queries.fasta" "$w/mt_double.fasta" "$w/mt_followup.tsv" > "$w/mt_exact.tsv"
awk '/^>/{keep=$0 ~ /^>Q(005|009|012|015|016|021|022|023|024)$/} keep' "$w/queries.fasta" > "$w/mt_preference_queries.fasta"
OMP_NUM_THREADS=5 "$w/mt_bound" "$w/mt_preference_queries.fasta" "$w/mt_double.fasta" --preference-bound > "$w/mt_preference.tsv"
python "$s/reference.py" "$w" "$out"
python "$s/freeze.py" "$out" --work "$w"
```

Le gel couvre les exigences G2 de construction vérifiée, référence indépendante et plan fixé pour ce panel. Pour G3, contrôler les hashes avec `python benchmark/scripts/identity_numt_v2_reference/freeze.py benchmark/reports/identity_numt_v2_reference_01 --verify`. Vérifier ensuite l’identité du code, des paramètres et de l’index officiel, la capacité du runner, les retours par read et la séparation des sorties. L’évaluation officielle reste à autoriser et à exécuter séparément. Les sorties de cette mission concernent uniquement la référence et sa couverture.

**REFERENCE_FROZEN_READY_FOR_G3**
