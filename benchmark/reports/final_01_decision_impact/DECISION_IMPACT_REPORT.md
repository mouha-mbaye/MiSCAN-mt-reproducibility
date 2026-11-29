# F01 — Impact décisionnel des discordances Identity/NUMT

**Les sept discordances du cœur test ne changent pas l’appartenance au jeu mitochondrial.** Les deux parcours excluent les 20 reads pour signal nucléaire, soit **20/20 accords de statut et 100 % à poids égal sur 12 blocs**. Pour les sept discordances de classe, le motif détaillé passe d’un avantage nucléaire sur un concurrent mitochondrial au motif nucléaire seul. L’accord de statut de 100 % coexiste avec un accord de classe de 65,0 % en reads et 66,7 % par bloc dans l’analyse gelée. Les deux mesures décrivent des sorties différentes de la même exécution. [Analyse multiclasses gelée](../identity_numt_v2_evaluation_01/IDENTITY_NUMT_V2_EVALUATION_01_REPORT.md)

## Politique effective

Le helper `evaluate_subject_eligibility()` travaille par sujet et locus à partir des preuves calculées par `evaluate_read_evidence()`. La classe Identity et le score AS ne pilotent aucune branche. Les scores servent à sélectionner ou à présenter les alignements en amont et les meilleurs reads dans la sortie. Le scénario `primary` s’applique ici aux fragments déjà gelés avec le trimming Mott à 0,02. La valeur historique `trimming.primary_cutoff: 0.05` du YAML d’éligibilité n’est pas utilisée par ces helpers pour retrimmer ou sélectionner le jeu de la variante. La qualité agit en amont par le trimming. Le seuil Phred 20 concerne l’appel de variants en aval. [Politique R](../../../R/analytical_eligibility.R#L37) · [Configuration d’éligibilité](../../../config/analytical_eligibility.yml#L32) · [Configuration des variants](../../../config/variant_calling.yml#L5)

- **Read informatif.** L ≥ 100 dans les deux loci. Un support mt requiert un hit, un locus cohérent, ≥ 100 bases query alignées et une identité/couverture d’au moins 0,95/0,50 en D-loop ou 0,97/0,40 en MT-CYB. Une cohérence de locus inconnue est tolérée par le helper. La route cutoff assimile cette cohérence à la présence d’un hit mt. La route générique joint le drapeau post-QC basé sur le chevauchement des intervalles des primaires et de la cible. Tous les hits mt de ce benchmark chevauchent la cible déclarée dans la route générique. [Route cutoff](../../../bin/define_analytical_set.R#L41) · [Drapeau post-QC](../../../bin/post_alignment_qc.R#L161) · [Couverture cible](../../../bin/summarize_alignment.R#L124)
- **Signal nucléaire.** Un hit crédible requiert L ≥ 100, ≥ 100 bases alignées et I ≥ 0,95. Il entraîne l’exclusion s’il n’y a pas de hit mt ou, en présence des deux hits, si le nucléaire dépasse le mt d’au moins 0,02 en identité **ou** 0,15 en couverture **ou** 100 bases alignées. L’évidence read `mt` applique en plus des marges mt de 0,01, 0,10 ou 50 bases face à un nucléaire crédible. La décision sujet-locus utilise `mt_supported`, et un filtre distinct en aval requiert une preuve read `mt` pour contribuer aux variants. [Helper](../../../R/analytical_eligibility.R#L44) · [Filtre de contribution](../../../bin/call_variants.R#L73)
- **Priorité et nomenclature.** Aucun read informatif → `insufficient_information`. Ensuite, dans l’ordre, conflit entre reads si l’option est active → `excluded_conflicting_reads`, complexité exclue dans le scénario → `excluded_complex_alignment`, signal nucléaire → `excluded_nuclear_signal`, support mt robuste → `eligible_mtDNA`, hit mt sous le seuil → `excluded_low_mt_support`, sinon `insufficient_information`. Le conflit nécessite plusieurs reads. Les 51 identifiants synthétiques désignent ici des unités sujet-locus à un read. [Helper](../../../R/analytical_eligibility.R#L63)

| Classe Identity | Statut possible à entrées identiques, scénario `primary`, un read |
| --- | --- |
| `too_short_to_interpret` | insufficient_information à L < 100 |
| `complex_alignment` | excluded_complex_alignment à L ≥ 100 et indicateur complexe actif |
| `unmapped_both` | insufficient_information avec les deux indicateurs de hit faux |
| `mt_only_detected` | eligible_mtDNA si critères mt satisfaits, sinon excluded_low_mt_support |
| `nuclear_only_detected` | excluded_nuclear_signal si hit nucléaire crédible, sinon insufficient_information |
| `competitive_mt_nuclear` | eligible_mtDNA si critères mt satisfaits, sinon excluded_low_mt_support. Les marges de proximité Identity ne peuvent atteindre les marges nucléaires de la politique. |
| `mitochondrial_preferred` | excluded_nuclear_signal si dominance nucléaire selon la politique, sinon eligible_mtDNA si support mt, sinon excluded_low_mt_support |
| `nuclear_preferred` | excluded_nuclear_signal si dominance nucléaire selon la politique, sinon eligible_mtDNA si support mt, sinon excluded_low_mt_support |
| `uncertain` | excluded_nuclear_signal si dominance nucléaire selon la politique, sinon eligible_mtDNA si support mt, sinon excluded_low_mt_support |

## Méthode post hoc

Le plan primaire, le gel de référence et le sceau des sorties Kaggle v2 ont été vérifiés en réutilisant la preuve existante pour l’index et les références volumineuses. Pour les 51 reads, le code exécute isolément les vraies fonctions de reconstruction des métriques cutoff et d’éligibilité sur les PAF et métriques gelés. Les décisions sont **reproduites** et les sorties officielles initiales portent sur l’identité. Les décisions obtenues à partir du résumé scellé complété avec le drapeau de locus post-QC concordent en statut et en motif pour 51/51 reads. [Résultats et traçabilité](DECISION_IMPACT_RESULTS.xlsx)

La référence décisionnelle est une **projection de la politique native sur la référence opérationnelle gelée**. La longueur indépendante retenue et le locus cible de construction sont communs aux deux parcours. Pour la référence, les meilleurs chemins C1-P gelés fournissent I=M/T, B et C=B/L, les deltas correspondants et le chevauchement du locus sur le rCRS, avec déroulement circulaire. Tous les ex æquo et toutes les classes admissibles sont propagés. La complexité suit la classe opérationnelle de chaque possibilité. La présence opérationnelle suit l’état de support C1-P. Les métriques d’alignement natives ne sont pas réutilisées côté référence. Cette convention distingue les supports C1-P des hits natifs, qui peuvent exister sans qualification C1-P, et borne la projection aux preuves archivées. La vérification avec la convention de locus cutoff donne les mêmes décisions sur ces chemins. Pour L < 100, la longueur suffit avant toute règle d’alignement. Cette référence dérivée partage la politique et des entrées avec la décision reproduite. Elle ne fournit ni vérité de provenance ni référence clinique. [Référence et plan gelés](../identity_numt_v2_reference_01/ANALYSIS_PLAN.md)

L’accord compare les six **statuts**. La catégorie A conserve le statut et le motif R. La catégorie B change le motif R ou le statut détaillé parmi des issues non éligibles. C et D désignent respectivement une inclusion et une exclusion indues relativement à cette projection. E conserve l’incertitude lorsque la conséquence diffère entre possibilités. Les accords et matrices portent sur les références décisionnelles uniques. Le poids de chaque bloc test adjudicable est égal et réparti entre ses reads décisionnellement adjudicables. Les échecs face à une décision unique comptent comme désaccords. Les ensembles de décisions et leur compatibilité restent visibles à part.

## Cœur test et panneaux secondaires

Pour le cœur test, couverture décisionnelle **20/20** et **12/12** blocs. La seule cellule non nulle des matrices brutes et pondérées est `excluded_nuclear_signal` → `excluded_nuclear_signal` (20 reads, masse 1). Il y a zéro inclusion indue, zéro exclusion indue, zéro changement de statut détaillé entre motifs d’exclusion, zéro échec et zéro décision indéterminée. Les sept changements de motif R sont `nuclear_alignment_substantially_better` → `nuclear_only_high_confidence`. Les 13 autres reads conservent classe, statut et motif. [Matrices et résultats par bloc](DECISION_IMPACT_RESULTS.xlsx)

| Panneau | Statuts concordants / uniques | Inclusions indues | Exclusions indues | B · Motif changé |
| --- | --- | --- | --- | --- |
| Cœur test | 20/20 | 0 | 0 | 7 |
| Cœur développement | 6/6 | 0 | 0 | 4 |
| Contrôles mitochondriaux fixes | 6/6 | 0 | 0 | 0 |
| Défis de contexte développement | 1/1 | 0 | 0 | 0 |
| Défis de contexte test | 9/10 | 0 | 0 | 3 |
| Défis fixes | 3/3 | 0 | 0 | 0 |
| Ensemble descriptif | 45/46 | 0 | 0 | 14 |

Les 46 classes ponctuelles donnent chacune une décision unique et totalisent **45/46 accords de statut (97,8 %)**, avec **46/46 accords d’appartenance binaire**. Les 28 classes concordantes ont aussi un statut et un motif concordants. Sur les 18 discordances de classe, quatre sont A et 14 sont B. Parmi ces 14, 13 conservent le statut `excluded_nuclear_signal` mais changent de motif R lorsque le concurrent mt est absent du PAF. `D:N1` est le seul changement de statut détaillé. Le PAF fournit un hit nucléaire à 100 bases alignées, avec `nn:i:1` et 99 colonnes dans le dénominateur d’identité natif. La référence exige 100 paires ACGT et conduit à `insufficient_information`. Les deux parcours laissent le read hors du jeu mt. [Conséquences individuelles](DECISION_IMPACT_RESULTS.xlsx) · [Discordances et preuves PAF](../identity_numt_v2_evaluation_01/IDENTITY_NUMT_V2_DISCREPANCIES.xlsx)

**Supports nucléaires non détectés.** `MT:LINEAIRE250`, `M2:CYB100`, `M2:POLYC` et `D:Q_INTERNE` sont éligibles dans les deux parcours. Leurs meilleurs chemins nucléaires gelés sont C1-P, avec I ≈ 0,882, 0,940, 0,890 et 0,940, sous le seuil natif 0,95. Aucun chemin nucléaire archivé pour ces quatre reads ne satisfait conjointement I ≥ 0,95 et B ≥ 100. Le support mt franchit les seuils de son locus. La non-détection du concurrent nucléaire modifie la classe, sans inclusion indue établie par cette politique. `M2:CYB100` et `D:Q_INTERNE` partagent le même fragment retenu et le même chemin nucléaire de référence. [Chemins projetés et preuves](DECISION_IMPACT_RESULTS.xlsx)

## Références partielles

| Read | Statuts admissibles | Statut reproduit | Conséquence sur l’appartenance |
| --- | --- | --- | --- |
| `D:CHIMERE` | `eligible_mtDNA`, `excluded_complex_alignment` | `eligible_mtDNA` | Indéterminée |
| `D:CHIM_NUC_MT` | `eligible_mtDNA`, `excluded_complex_alignment` | `eligible_mtDNA` | Indéterminée |
| `D:CHIM_CERCLE_RC` | `excluded_nuclear_signal`, `excluded_complex_alignment` | `excluded_complex_alignment` | Non éligible dans les deux parcours |
| `D:CHIM_MT40` | `excluded_nuclear_signal`, `excluded_complex_alignment` | `excluded_nuclear_signal` | Non éligible dans les deux parcours |
| `D:Q_ANCRAGE` | `excluded_nuclear_signal`, `excluded_complex_alignment` | `excluded_complex_alignment` | Non éligible dans les deux parcours |

Les cinq statuts reproduits appartiennent à leur ensemble dérivé. Aucune paire de classes admissibles ne se réduit à un seul **statut détaillé**. Trois ensembles se réduisent à une seule décision **binaire** non éligible. `D:CHIM_MT40` demeure incompatible en classification mais compatible en statut. Son motif nucléaire seul diffère des deux motifs dérivés. Pour `D:CHIMERE` et `D:CHIM_NUC_MT`, l’inclusion est possible d’après une explication admissible et indue d’après l’autre. Aucune inclusion certaine hors politique n’est donc établie, et la décision binaire reste indéterminée pour ces deux reads. Les deux unités reçoivent `eligible_mtDNA` avec une preuve read `uncertain` dans le helper utilisé ici. Le filtre de contribution en aval est distinct. Sur les 51 unités, 46 ont un statut de référence unique et 49 une appartenance binaire unique. Les 49 appartenances binaires déterminées concordent. [Références partielles et branches](DECISION_IMPACT_RESULTS.xlsx)

## Portée pour l’article et pour l’ablation

Dans ces 12 blocs nucléaires sélectionnés, les sept non-détections concurrentes mt masquent la préférence comparative mais préservent l’exclusion pour signal nucléaire. Le cœur ne contient aucun positif d’éligibilité. Les contrôles mt illustrent la différence entre homologie nucléaire C1-P et signal nucléaire suffisant au seuil d’éligibilité. Les chimères illustrent le caractère conditionnel des décisions lorsque la structure reste partielle, ainsi que la distinction entre éligibilité sujet-locus et contribution par read. Les résultats portent sur ce benchmark synthétique post-base-calling, ses deux loci et ses références fixes. Ils ne permettent pas d’estimer une sensibilité générale aux NUMTs, de conclure à une absence de support à partir d’un PAF vide, ni d’inférer une performance clinique ou un changement de variants finaux.

Pour l’ablation suivante, conserver séparément la classe Identity, le statut sujet-locus, le motif R et la preuve read `mt`. Mesurer les transitions d’appartenance par bloc et les changements de motif, en gardant le dénominateur gelé et les ensembles partiels. Suivre spécifiquement les pertes de concurrents mt, les quatre concurrents nucléaires sous le seuil, le cas ambigu `D:N1` et les chimères à statut conditionnel. Toute mesure de l’effet sur les variants exigera des sorties comparables au stade d’appel.

## Reproduction

```bash
[local path withheld] -B \
  benchmark/reports/final_01_decision_impact/reproduce.py \
  --output /tmp/final_01_decision_impact
```

[Table machine canonique](decision_impact.tsv) · [Manifeste Kaggle v2](../identity_numt_v2_evaluation_01/KAGGLE_EXECUTION_MANIFEST.json)

**DECISION_IMPACT_COMPLETE**
