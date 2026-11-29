# F03 — Ablation finale du contrôle NUMT et de la callabilité

**Le contrôle nucléaire a changé le motif de sélection et la contribution de deux reads dans C v2, sans modifier l’appartenance sujet-locus.** Dans A/B, il a conservé exactement les mêmes unités, reads et appels. Aux dix sites SNV fixés, la callabilité a réduit les dénominateurs de 40 à 240 sujets selon le site. Les numérateurs sont identiques dans les quatre configurations.

## Méthodes et intégrité

Application des cinq endpoints prédéfinis dans F02. M0 désactive le signal nucléaire et utilise le dénominateur nominal. M1 restaure le contrôle nucléaire. M2 applique le dénominateur callable à la sélection M0. M3 associe les deux composantes. M0 est un comparateur interne. Le scénario `primary`, Mott 0,02, le seuil Q20, le rCRS, la circularité et les règles SNV sont communs. [Contrat F02](../final_02_ablation_design/ABLATION_PLAN.yml)

Le harness évalue les expressions R de production pour les deux routes. Après validation des PAF archivés, le bras masqué transmet une vue typée vide des données nucléaires aux expressions isolées. Le fichier PAF reste intact. Les règles propres à chaque route reconstruisent la complexité mt seule, avec les bornes circulaires de la route considérée. La porte du caller conserve la jointure à `eligible_mtDNA` et l’exigence d’une preuve read `mt`. Les comparaisons de dénominateur réutilisent une même réconciliation par bras nucléaire. [Harness R](ablate_policy.R) · [Script de reproduction](reproduce.py)

Les cinq membres communs A/B et Kaggle v1 sont identiques. Le PAF nucléaire v1 est scellé et provient du GRCh38.p14 nucléaire complet. Le sceau C v2 et le gel de sa référence concordent. Le bras natif C reproduit les **51 statuts et motifs de F01**. Les univers qualifiés contiennent 260 événements A et 701 observations B. Les dix clés A (locus, position, REF, ALT) correspondent aux domaines cibles. Le contrôle de projection a retrouvé **11763 observations identiques sur 27 reads** sélectionnés par scénario, à partir des CIGAR archivés. Le locus synthétique non configuré `NUMT` reste dans l’inventaire pour 140 reads et 120 unités, sans réattribution de locus. Les cinq références partielles de C restent sous forme d’ensembles. [Classeur et traçabilité](ABLATION_FINAL_RESULTS.xlsx) · [Inventaire A/B](inventaire_ab.tsv)

## GATE et CONTRIB

**A/B.** Les deux bras sélectionnent **540/580 sujets-locus et 600/660 reads**. Les 40 autres sujets-locus restent `insufficient_information` et leurs 60 reads sont non informatifs. Les statuts, motifs, preuves read et identifiants des contributeurs restent identiques. Chaque unité éligible a au moins un contributeur dans les deux bras.

**C v2.** Les mêmes **10/51 unités** sont éligibles sous les deux politiques. Le contrôle nucléaire modifie **35/51 statuts et motifs**. Les 29 transitions depuis `insufficient_information` et quatre depuis `excluded_low_mt_support` aboutissent à `excluded_nuclear_signal`. Deux autres passent de `excluded_low_mt_support` à `excluded_complex_alignment`. Les preuves changent pour **37/51 reads**. Les transitions vers la preuve nucléaire ou complexe concernent les 35 précédents. Deux autres reads passent de la preuve `mt` à `uncertain`. [Transitions détaillées](transitions.tsv)

| Panneau C | Unités | Statuts changés | Éligibles masqué → natif | Contributeurs masqué → natif | Accord statut F01 masqué → natif |
| --- | --- | --- | --- | --- | --- |
| Cœur test | 20 | 20 | 0 → 0 | 0 → 0 | 0/20 → 20/20 |
| Cœur développement | 6 | 6 | 0 → 0 | 0 → 0 | 0/6 → 6/6 |
| Contrôles mitochondriaux fixes | 6 | 0 | 6 → 6 | 6 → 6 | 6/6 → 6/6 |
| Défis de contexte développement | 2 | 1 | 1 → 1 | 1 → 0 | 0/1 → 1/1 |
| Défis de contexte test | 14 | 8 | 1 → 1 | 1 → 0 | 6/10 → 9/10 |
| Défis fixes | 3 | 0 | 2 → 2 | 2 → 2 | 3/3 → 3/3 |

Au cœur test, les 20 unités restent hors du jeu mt dans les deux bras et aucun read ne contribue. Le bras natif restitue à tous le statut de référence `excluded_nuclear_signal`. Le bras masqué restitue zéro statut détaillé sur 20 et les 20 décisions binaires. L’accord détaillé à poids égal sur 12 blocs est **0,0 % → 100,0 %**. L’accord binaire à poids égal reste **100 %**. La couverture décisionnelle détaillée et binaire est de 100 % dans les deux bras. Dans C ensemble, les accords détaillés sont **15/46 → 45/46**. Les 49 appartenances déterminées concordent dans les deux bras. Les statuts reproduits appartiennent à l’ensemble de référence pour **2/5 → 5/5** cas partiels. Cette compatibilité ne transforme aucun ensemble en label ponctuel. [Blocs et sélections C](selection_c.tsv)

**Garde native C.** `D:CHIMERE` et `D:CHIM_NUC_MT` restent éligibles au niveau sujet-locus, mais leurs preuves read passent de `mt` à `uncertain`. Les deux hits natifs couvrent chacun 0,50 du fragment à identité 1. La préférence mt exigée au niveau read face à un nucléaire crédible n’est pas satisfaite. Les contributeurs passent donc de **10/51 à 8/51**. Dans le bras natif, les deux unités éligibles sans contributeur déclenchent la garde. Elles ont une appartenance de référence indéterminée. Ces résultats indiquent un changement du filtrage et un arrêt du caller sur ce lot. Aucun variant C n’a été appelé dans cette étude. [Garde et issues](gardes_et_na.tsv) · [Preuves et contribution](contribution_reads.tsv)

## A260 et B701

**A260.** Les deux bras conservent **260/260 substitutions exactes au niveau read–position–REF/ALT** après les portes (140/140 D-loop, 120/120 MT-CYB). Pertes par sélection, pertes par projection et échecs sont tous nuls. L’ablation préserve donc les événements qualifiés de A. [Événements individuels](a260.tsv)

**B701.** Avant sélection, **640/640 observations attendues callables** le sont, et **61/61 attendues non callables** le restent. Les états observés se répartissent en 360 `reference`, 280 `variant`, 40 `ambiguous`, 1 `low_quality` et 20 `not_callable`. Dans les deux loci configurés, **580/641** observations sont callables et retenues sous les deux bras (300 REF et 280 variantes). Parmi les 61 autres, 40 demeurent ambiguës, une reste sous Q20, et 20 appartiennent à des unités filtrées avant l’appel. Les deux parcours produisent le même tableau. Les 60 lignes `NUMT` restent dans le contrôle qualifié avant les portes uniquement. La callabilité décrit la qualité d’une observation de position. Un état non callable ne constitue pas un appel de référence. [Observations et états](b701.tsv)

## Dénominateurs et contrastes

Les deux bras A/B passent la garde native. Aux dix clés, une réconciliation par bras utilise exactement les mêmes contributeurs. Le contrôle des fichiers par site confirme **10/10 ensembles d’appels identiques entre bras et 10/10 numérateurs K identiques**. Les deux vues de chaque bras conservent les mêmes états et le même K. Le dénominateur nominal inclut les unités éligibles avec une position non callable. Le dénominateur callable conserve les états natifs `reference`, `variant` et `deletion`. Les dix dénominateurs sont non nuls.

| Locus | Position | REF→ALT | K | D nominal | D callable | REF | Autres callables | Non callables | Nominal | Callable |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DLOOP | 1 | G→T | 20 | 300 | 60 | 40 | 0 | 240 | 6,7 % | 33,3 % |
| DLOOP | 16123 | T→A | 20 | 300 | 179 | 159 | 0 | 121 | 6,7 % | 11,2 % |
| DLOOP | 16223 | C→G | 79 | 300 | 159 | 80 | 0 | 141 | 26,3 % | 49,7 % |
| DLOOP | 16323 | T→A | 20 | 300 | 180 | 160 | 0 | 120 | 6,7 % | 11,1 % |
| DLOOP | 16569 | G→T | 20 | 300 | 60 | 40 | 0 | 240 | 6,7 % | 33,3 % |
| MTCYB | 14896 | C→G | 20 | 240 | 200 | 180 | 0 | 40 | 8,3 % | 10,0 % |
| MTCYB | 15046 | A→C | 40 | 240 | 140 | 100 | 0 | 100 | 16,7 % | 28,6 % |
| MTCYB | 15196 | A→C | 20 | 240 | 160 | 140 | 0 | 80 | 8,3 % | 12,5 % |
| MTCYB | 15664 | C→T | 20 | 240 | 60 | 40 | 0 | 180 | 8,3 % | 33,3 % |
| MTCYB | 15734 | G→A | 20 | 240 | 60 | 40 | 0 | 180 | 8,3 % | 33,3 % |

Sur les dix clés, **1 442 des 2 700 cellules sujet-position nominales** sont non callables (53,4 %). Ces effectifs cumulent des positions sur les mêmes sujets. Les écarts de proportion entre les deux vues vont de **1,7 à 26,7 points de pourcentage**, avec K fixe. À la position 1 du D-loop, **20/300 (6,7 %) → 20/60 (33,3 %)**. Pour m.16223C>G, K=79 compte 19 appels réconciliés du scénario D08 en plus des scénarios qui portent les événements qualifiés. Ce numérateur opérationnel de site et le dénominateur de récupération A260 portent sur des unités différentes. Les 19 appels hors membership A ne sont pas classés comme faux positifs. [Dénominateurs et partitions](denominateurs_sites.tsv) · [États sujet-position](appels_sujet_site.tsv)

![Effet du dénominateur aux dix clés SNV prédéfinies](figures/denominateurs_sites.png)

[Données sources](figures/denominateurs_sites.tsv) · [Version vectorielle](figures/denominateurs_sites.svg)

| Contraste | Sélection et appels | Dénominateur et proportion aux dix clés A/B |
| --- | --- | --- |
| M1 − M0 | Contrôle nucléaire avec nominal. Aucun changement de contributeur ou d’appel A/B. Dans C, 35 changements de statut, deux contributeurs en moins et garde fermée en natif. | ΔK=0, ΔD=0 et Δproportion=0 pour A/B. |
| M3 − M2 | Même contraste nucléaire avec callable. Les effets sur les portes sont identiques à M1 − M0. | ΔK=0, ΔD=0 et Δproportion=0 pour A/B. |
| M2 − M0 | Même sélection masquée et mêmes appels A/B. | Remplacement de D nominal par D callable. ΔK=0 et hausse de 1,7 à 26,7 points. |
| M3 − M1 | Même sélection native et mêmes appels A/B. | Mêmes écarts de dénominateur et proportion qu’en M2 − M0. |
| M3 − M0 | Synthèse descriptive. Appels A/B identiques et même récupération A260. | Mêmes écarts de proportion puisque la sélection A/B est identique. |

Les contrastes sujet-position sont limités à A/B. Les seuls NA structurels sont ceux du périmètre C, de la garde et des références partielles, détaillés dans le classeur. Les opérations locales prévues ont réussi. Aucun test statistique n’a été appliqué. [Table des contrastes](contrastes_sites.tsv)

## Final scientific claims for Article 2

- **Qualification nucléaire au cœur C.** Au niveau sujet-locus, l’accord de statut avec la politique de référence passe de 0/20 à 20/20 et de 0 % à 100 % à poids égal sur 12 blocs. L’appartenance au jeu mt reste identique. Le cœur comporte des blocs nucléaires sélectionnés et aucun éligible. Le résultat mesure l’attribution d’un motif d’exclusion dans ce périmètre.
- **Garde de contribution C.** Sur 51 reads, la politique native conserve 8 contributeurs contre 10 après masquage nucléaire, pour les mêmes 10 unités éligibles. Deux preuves `uncertain` créent des unités sans contributeur et ferment la garde. Leur appartenance de référence reste indéterminée. Le résultat documente la cohérence exigée entre les deux portes.
- **Conservation A/B.** Les mêmes 540/580 unités et 600/660 reads contribuent à une récupération de 260/260 SNV qualifiés dans les deux bras. Le contrôle nucléaire n’a changé aucun appel aux dix clés testées. Ces résultats se limitent aux loci configurés et aux événements qualifiés des données synthétiques.
- **Dénominateur callable A/B.** Sur 2 700 cellules sujet-position nominales aux dix clés, 1 258 sont callables. Le passage au dénominateur callable change les proportions de 1,7 à 26,7 points avec un K invariant. Il rend explicite le nombre d’unités réellement évaluables. Ces proportions sont descriptives de la construction synthétique.

Dans les périmètres évalués, l’apport mesuré du workflow intégré est l’attribution du signal nucléaire, l’application d’une garde individuelle de contribution et l’explicitation des dénominateurs observables, avec maintien des appels SNV A/B. Ces résultats ne quantifient ni une sensibilité générale aux NUMTs, ni une performance clinique, ni un effet sur les variants C v2.

Reproduction depuis la racine du dépôt, avec les archives en place et une destination neuve.

```bash
MPLCONFIGDIR=/tmp/idv2-f03-mpl [local path withheld] -B \
  benchmark/reports/final_03_ablation/reproduce.py --output /tmp/ablation_f03_reproduction
```

**ABLATION_COMPLETE_WITH_SCOPE_LIMITATIONS_READY_FOR_MANUSCRIPT**
