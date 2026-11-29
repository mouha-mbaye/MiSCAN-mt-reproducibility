# Identity/NUMT v2 — Évaluation officielle 01

**Résultat primaire.** Le pipeline concorde avec la référence opérationnelle pour **13/20 reads (65,0 %)** du cœur test. L’accord moyen à poids égal par bloc est **66,7 % sur 12 blocs**. La couverture d’adjudication est de 100,0 % en reads et de 100,0 % à poids égal par bloc. Les 7 discordances sont des préférences nucléaires gelées classées « nucléaire seul » par le pipeline. Chacune présente un chemin mt C1-P indépendant et aucune ligne de PAF mt natif.

## Intégrité et exécution

Les fichiers du gel de référence et du plan d’analyse ont été vérifiés. La preuve G3 préexistante couvre les gros fichiers nucléaires. Le gel de la référence du 27 novembre 2026 précède le sceau officiel du `2026-11-27T18:18:25.473823+00:00`. L’archive Kaggle v2 correspond à son SHA-256 vérifié, `1926104cc0e6a8a426ba4bc0954801c25533c00a28dd0b60735694fedee3a3be`. Les 35 empreintes du sceau, les allocations et les identifiants des 51 reads ont été contrôlés. Les quatre étapes officielles ont terminé avec un code retour nul. La classification compte 51 identifiants uniques, sans sortie absente ni classe invalide. Les preuves d’exécution indiquent minimap2 2.31-r1302, R 4.5.1, dplyr 1.1.4 et GNU time 1.10. [Manifeste Kaggle](KAGGLE_EXECUTION_MANIFEST.json) · [Sceau natif](native/execution_manifest.json) · [Plan gelé](../identity_numt_v2_reference_01/ANALYSIS_PLAN.md)

## Trimming

Les 51/51 reads concordent sur la longueur brute, l’intervalle retenu converti en coordonnées 0-based semi-ouvertes, la longueur et la séquence retenues ainsi que le statut de trimming. Les qualités retenues et le score Mott concordent également. Le contrôle compte 0 discordance, 1 fragment vide et 3 fragments non vides de moins de 100 pb. Les quatre cas de longueur non informative restent au dénominateur de leur panneau. [Comparaison par read](IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx) · [QA indépendante](../identity_numt_v2_construction_01/IDENTITY_NUMT_V2_CONSTRUCTION_QA.xlsx)

| Read | Brut → retenu (pb) | Conséquence observée |
| --- | --- | --- |
| `D:Q_BORDS` | 100 → 88 | Classe courte conforme. |
| `D:Q_FLANC` | 293 → 233 | Flanc entièrement retiré. La préférence nucléaire persiste et les séquences retenues coïncident avec le parent sans flanc. |
| `D:Q_JONCTION` | 240 → 110 | Contribution mt et jonction éliminées. Seul le signal nucléaire subsiste et la référence est ponctuelle. |
| `D:Q_ANCRAGE` | 220 → 195 | Jonction conservée à l’offset 45. Prédiction complexe compatible avec la référence partielle. |
| `D:Q_INTERNE` | 100 → 100 | La base Q10 interne reste retenue. Le parent et le contraste partagent la discordance de présence nucléaire. |
| `D:Q_GLOBAL` | 300 → 0 | Le read vide reste dans la classification et reçoit la classe courte. |

## Cœur test

Les 20 reads décrivent 12 blocs nucléaires sélectionnés. Les 12 blocs ont au moins une référence ponctuelle. Le nombre de blocs sans adjudication est 0. L’accord par bloc vaut 1 pour 8 blocs et 0 pour 4 blocs. Les blocs d’accord nul sont `MAF_1900_MTCYB_1`, `MAF_2896_Dloop_1`, `MAF_4160_MTCYB_1`, `MAF_820_MTCYB_1`. Les versions éditées et les bras avec flanc restent rattachés à leurs blocs.

La confusion brute compte 11 `nuclear_only_detected` corrects, deux `nuclear_preferred` corrects et sept `nuclear_preferred` appelés `nuclear_only_detected`. Les mêmes cellules portent respectivement 7/12, 1/12 et 4/12 du poids total des blocs. Le nombre d’échecs est 0. La matrice pondérée donne une masse totale de 1. Chaque bloc adjudicable contribue pour 1/12, réparti entre ses reads à label ponctuel. [Matrices et supports](IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx) · [Données de la figure de confusion](figures/confusion_coeur_test.tsv) · [Données par bloc](figures/accord_par_bloc.tsv)

![Matrice du cœur test](figures/confusion_coeur_test.png)

![Accords et discordances par bloc nucléaire](figures/accord_par_bloc.png)

| Classe | Attendus reads / blocs | Prédits reads / blocs | Précision brute | Rappel brut | F1 brut | Précision par bloc | Rappel par bloc | F1 par bloc |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `too_short_to_interpret` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `complex_alignment` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `unmapped_both` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `mt_only_detected` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `nuclear_only_detected` | 11 / 7 | 18 / 11 | 0,611 | 1,000 | 0,759 | 0,636 | 1,000 | 0,778 |
| `competitive_mt_nuclear` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `mitochondrial_preferred` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `nuclear_preferred` | 9 / 5 | 2 / 1 | 1,000 | 0,222 | 0,364 | 1,000 | 0,200 | 0,333 |
| `uncertain` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `execution_failure` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |

Le macro-F1 vaut 0,561 en reads et 0,556 à poids égal par bloc, calculé sur les deux classes attendues. Le F1 est `NA` si l’attendu ou le prédit est nul. Un attendu nul donne un rappel `NA`. Un prédit nul donne une précision `NA` et un rappel nul si l’attendu est positif. Deux supports positifs et aucun vrai positif donnent un F1 nul. Un F1 indéfini pour une classe attendue rend le macro-F1 `NA`. Cette convention diffère du F1 standard dans certains cas d’absence. Les sept autres classes restent visibles avec leurs supports nuls. La classe `nuclear_preferred` est attendue dans cinq blocs et prédite dans un seul, malgré une précision descriptive de 1 pour ses deux prédictions.

## Panneaux secondaires

| Panneau | Inscrits | Ponctuels | Accords | Discordances | Échecs | Partiels | Compatibles | Incompatibles |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Cœur développement | 6 | 6 | 2 | 4 | 0 | 0 | 0 | 0 |
| Contrôles mitochondriaux fixes | 6 | 6 | 3 | 3 | 0 | 0 | 0 | 0 |
| Défis de contexte développement | 2 | 1 | 1 | 0 | 0 | 1 | 1 | 0 |
| Défis de contexte test | 14 | 10 | 7 | 3 | 0 | 4 | 3 | 1 |
| Défis fixes | 3 | 3 | 2 | 1 | 0 | 0 | 0 | 0 |

La synthèse de l’ensemble des 46 références ponctuelles donne 28/46 accords (60,9 %), 18 discordances et zéro échec. Ce ratio est descriptif et mélange des panneaux aux objectifs différents. Les six contrôles mt présentent tous un signal mt natif, avec trois préférences mitochondriales concordantes et trois appels mt seuls alors que la référence a aussi un support nucléaire qualifié.

Les cinq références partielles sont analysées en compatibilité. Quatre prédictions appartiennent à l’ensemble gelé. Une est hors ensemble. Ces résultats ne reçoivent aucun crédit d’accord ponctuel.

| Read | Ensemble admissible gelé | Classe native | Issue |
| --- | --- | --- | --- |
| `D:CHIMERE` | `complex_alignment`, `competitive_mt_nuclear` | `competitive_mt_nuclear` | compatible |
| `D:CHIM_NUC_MT` | `complex_alignment`, `competitive_mt_nuclear` | `competitive_mt_nuclear` | compatible |
| `D:CHIM_CERCLE_RC` | `complex_alignment`, `nuclear_preferred` | `complex_alignment` | compatible |
| `D:CHIM_MT40` | `complex_alignment`, `nuclear_preferred` | `nuclear_only_detected` | incompatible |
| `D:Q_ANCRAGE` | `complex_alignment`, `nuclear_preferred` | `complex_alignment` | compatible |

Les 33 contrastes gelés figurent dans le classeur. Les paires ne donnent aucun nouveau bloc indépendant. [Contrastes et sorties individuelles](IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx)

- **Flancs et éditions.** Les six ajouts de flanc réel conservent la classe native de leur parent. Trois paires gardent la discordance liée à la non-détection mt. Les deux substitutions conservent cette discordance. L’insertion de 1 pb et la délétion de 1 pb des deux autres paires du cœur conservent un accord nucléaire seul.
- **Frontière de longueur.** Les bras à 99 et 98 pb sont classés courts en accord avec la référence. À 100, 101 et 102 pb, le contexte `MAF_4160_MTCYB_1` reste informatif en longueur. Les bras sans ambiguïté portant un C1-P mt continuent à être appelés nucléaires seuls. Avec un N sur 100 pb (`D:N1`), l’alignement nucléaire natif subsiste malgré l’impossibilité d’atteindre P=100.
- **Compétition.** `D:COMP` est nucléaire préféré en accord avec la référence après édition du parent `MAF_2068_Dloop_1`. Le couple `D:COMP_GAP` et `D:COMP_FLANC` passe d’incertain à nucléaire préféré avec flanc, dans les deux méthodes. Les métriques natives changent simultanément avec le contexte. Le contraste ne permet pas d’isoler un effet propre d’AS face à S32.
- **Circularité et orientation.** Le contrôle circulaire, sa reverse-complement et l’insertion à la coupure gardent la préférence mt. La fenêtre linéaire du même contexte perd le signal nucléaire natif, alors que son C1-P nucléaire est vérifié. Cette paire change de fenêtre et ne démontre aucun effet causal isolé de la circularité.
- **Chimères et qualité.** Le contraste de jonction perd la contribution mt après trimming. Un autre conserve une jonction mais raccourcit l’ancrage mt. Les appels compétitifs ou complexes de ces défis sont compatibles avec plusieurs explications gelées. `D:CHIM_MT40` reste le seul défi partiel incompatible.

## Mécanismes des discordances

| Observation | Discordances ponctuelles | Incompatibilités partielles |
| --- | --- | --- |
| Support mt C1-P non détecté | 13 | 1 |
| Support nucléaire C1-P non détecté | 4 | 0 |
| Alignement natif sans qualification C1-P | 1 | 0 |

**Support concurrent non détecté.** Pour les sept discordances primaires, les meilleurs chemins mt gelés ont des identités G1 de 80,2 % à 84,3 % et couvrent 8,9 % à 100,0 % du fragment. Leurs scores S32 vont de 2 à 38. Les sept gardent un alignement nucléaire natif et ont un PAF mt vide. La perte du concurrent lors de l’observation est démontrée. Une sensibilité différente aux chemins divergents ou faiblement couverts est une explication plausible. L’étape précise de la chaîne heuristique, dont l’amorçage ou le filtrage, reste indéterminée. Certains chemins de développement traversent la coupure, mais les discordances du cœur incluent aussi des chemins linéaires. Le tableau des chemins conserve les ex æquo et les coordonnées selon leur référentiel.

**Qualification et dénominateurs.** Le PAF de `D:N1` porte `100M`, `nn:i:1` et 99 correspondances sur 99 colonnes comptées dans le dénominateur natif. L’identité et la couverture natives valent 1. La convention indépendante exige 100 paires ACGT. La discordance est attribuable à la distinction entre présence native et qualification C1-P. Sur les autres discordances ponctuelles, l’absence de l’une des deux lignes PAF empêche une comparaison AS bilatérale. Les valeurs S32 indépendantes ne sont pas des AS natifs et les deltas manquants restent manquants.

**Structure.** `D:CHIM_MT40` a un chemin mt C1-P vérifié et un split témoin dont la nécessité topologique demeure indéterminée. L’unique hit nucléaire et l’absence de ligne mt expliquent l’appel « nucléaire seul », hors de l’ensemble gelé. La perte de ce support mt est démontrée. Le rôle d’un alignement alternatif dans la structure reste ouvert. Aucun écart de trimming ne contribue aux discordances. Aucun défaut logiciel causal n’a été établi sur les 51 reads. [Dossiers individuels et preuves PAF](IDENTITY_NUMT_V2_DISCREPANCIES.xlsx) · [Preuves indépendantes](../identity_numt_v2_reference_01/IDENTITY_NUMT_V2_REFERENCE_EVIDENCE.xlsx)

## Fixtures logicielles

Les 10 fixtures abstraites ont été exécutées séparément. Les lignes `PASS` indiquent que le comportement attendu dans le périmètre testé est observé. SW10 présente un écart à la norme souhaitée de validation d’entrée. L’erreur observable de L manquant fait partie du test. Aucune fixture n’a subi d’échec technique. [Entrées et résultats détaillés](IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx)

| Fixture | Conformité | Observation |
| --- | --- | --- |
| SW01 | PASS | À 99 pb, C1-P échoue et la classe courte prévaut sur l’indicateur de complexité. |
| SW02 | PASS | P=100 et I=0,80 qualifient le support avec S32=0. |
| SW03 | PASS | Un gap D1 et un clip laissent P=100, T=101 et S32=−4. C1-P est satisfait. |
| SW04 | PASS | C1-P est satisfait aux deux longueurs. C0 est satisfait à 160 pb (C=0,625), puis échoue à 220 pb (C≈0,455). |
| SW05 | PASS | À 50, compétitif. À 51, incertain. Comparaison séparée de S32 et d’AS sur les mêmes gardes. |
| SW06 | PASS | À 99, incertain. À 100, préférence mt lorsque les autres gardes sont égales. |
| SW07 | PASS | Côté mt, `UNKNOWN_SEARCH` avec recherche incomplète et `NEGATIVE_METHOD_BOUNDED` avec recherche caractérisée et achevée. Avec deux indicateurs de hit faux, la production rend `unmapped_both` et ne reçoit aucune preuve de complétion. |
| SW08 | PASS | Un exclusif à 49 ou un chevauchement à 11 laisse la structure indéterminée. À 50/10, le split est témoin. Une explication collinéaire admissible rend la structure simple. Le natif rend complexe lorsque son indicateur est vrai. |
| SW09 | PASS | Sur les deux brins, les segments reconstituent les consommations à la coupure et une seule ouverture D1 (S32=64). L’AS du parent est compté une fois. |
| SW10 | ÉCART | Les deux parseurs acceptent un ID vide, L=NA et des coordonnées inversées. Le précontrôle PAF de Kaggle rejette ces trois cas. L=NA provoque une erreur au classifieur. Avec les autres gardes satisfaites, AS manquant laisse la classe compétitive. |

## Ressources computationnelles

Les mesures de `%e` et `%M` proviennent des fichiers GNU time. Le pic RSS est donné dans l’unité `kB` du journal Linux et converti en Mio en divisant par 1024. Le pic nucléaire v2 vaut 10,65 Gio.

| Étape | Temps GNU (s) | Pic RSS GNU (%M, kB) | Pic RSS (Mio) | Code retour |
| --- | --- | --- | --- | --- |
| trim | 0,41 | 75424 | 73,66 | 0 |
| mt | 0,16 | 25388 | 24,79 | 0 |
| nuclear | 29,89 | 11165764 | 10904,07 | 0 |
| classify | 1,44 | 78940 | 77,09 | 0 |

L’archive CPU v1 enregistre 43,95 s et 11167596 kB pour 780 requêtes sur le même index et avec les mêmes options, contre 29,89 s et 11165764 kB pour 50 requêtes v2. Le coût mémoire est proche dans ces deux exécutions. Les machines, sessions et jeux de requêtes peuvent contribuer aux écarts de temps. Les deux observations ne permettent pas d’estimer une loi de scalabilité.

## Interprétation et limites

Le pipeline a fourni des sorties valides pour tous les reads et a conservé le signal nucléaire dans toutes les observations du cœur test. Il a correctement séparé les classes longues et courtes aux frontières testées. La limite principale est la distinction entre « nucléaire seul » et « nucléaire préféré ». La préférence est retrouvée pour deux des neuf reads attendus et un des cinq blocs qui la représentent. Le comportement sur les contrôles et défis indique aussi qu’une sortie « seul » peut coexister avec un support concurrent vérifié. Les ambiguïtés à la frontière de longueur et la validation des entrées PAF méritent une attention distincte dans l’interprétation.

Les 12 blocs sont sélectionnés et non aléatoires. Le rCRS est fixe, le périmètre couvre MT-CYB et D-loop et seules deux classes sont représentées dans le cœur test. La référence opérationnelle repose sur des conventions de qualification, de recherche et de comparaison. Les reads synthétiques sont évalués après base-calling. L’estimand décrit l’accord dans ce périmètre. Il ne mesure ni la provenance biologique, ni une performance clinique. Le rapport ne généralise pas aux neuf classes et ne calcule aucun intervalle de confiance ni test statistique.

## Reproduction

Depuis la racine du dépôt, générer les trois livrables, le TSV canonique et les deux figures dans un répertoire de sortie neuf. Le programme réutilise les preuves des ressources lourdes, les chemins gelés et les sorties natives. Il lance uniquement les fixtures abstraites dans l’environnement Python de revue et avec le Rscript homologué.

```bash
MPLCONFIGDIR=/tmp/idv2-mpl [local path withheld] -B \
  benchmark/scripts/identity_numt_v2_evaluation/analyze.py \
  --output /tmp/identity_numt_v2_evaluation_reproduction
```

[Table machine canonique](identity_numt_v2_evaluation.tsv) · [Données et exports vectoriels des figures](figures/)

**EVALUATION_COMPLETE_READY_FOR_SCIENTIFIC_INTERPRETATION**
