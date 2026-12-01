# Identity/NUMT v2 — construction et QA

**51 reads synthétiques vérifiés.** Les 38 recettes initiales sont conservées. Les 13 ajouts comprennent trois contrôles rCRS, deux défis de compétition, trois compositions chimériques, trois bras Q appariés et deux indels. Le bloc de chaque descendant est celui de sa source nucléaire, avec rCRS fixe pour les parents mitochondriaux.

| Panneau | Reads | Destination |
|---|---:|---|
| Cœur développement | 6 | 4 blocs nucléaires |
| Cœur test prospectif | 20 | 12 blocs nucléaires |
| Contrôles mitochondriaux | 6 | Descriptifs sous rCRS fixe |
| Défis ciblés | 19 | 14 de contexte test, 2 de contexte développement et 3 sous rCRS fixe |
| Fixtures | 0 | 10 cas abstraits préparés, exécution ultérieure |

Les 16 contextes approuvés sont représentés. Le plan mobilise 26 fenêtres sources, dont 16 noyaux nucléaires, 6 extensions à flanc contigu et 4 fenêtres rCRS. Les fenêtres rCRS et leurs dérivés sont des contrôles de contexte fixe. Le jeu comprend 33 templates, 44 identifiants de variantes canoniques et 45 séquences brutes distinctes au sens littéral. Les bras Q partagent leur séquence. Les orientations directe et RC d’un même observable partagent sa variante canonique.

La provenance brute comprend 36 reads nucléaires, 9 mitochondriaux et 6 chimeric_origin. L’ajout de flanc nucléaire est une extraction contiguë dans GRCh38.p14. Les chimères explicites utilisent un seul parent nucléaire, dans le lot correspondant. Les recettes indiquent les parents, l’ordre des segments, leurs coordonnées, le brin et la jonction. La construction reste post-base-calling et conditionnelle à rCRS et GRCh38.p14 dans MT-CYB et D-loop.

## Construction vérifiée

Le générateur applique les événements sur le brin de référence positif, puis oriente chaque segment, concatène les segments dans l’ordre déclaré et applique les qualités en coordonnées du read final. Les coordonnées sont en base 0 demi-ouvertes. Une insertion se place avant la position indiquée et consomme zéro base parentale. Une délétion consomme exactement l’intervalle de `REF`. Sur rCRS, les positions peuvent dépasser 16 568 dans le repère déroulé et sont ramenées modulo 16 569 à l’extraction. Les multiples événements sont interprétés en coordonnées parentales avec rejet des références discordantes ou intervalles incompatibles. La préparation vérifie les empreintes des fenêtres sélectionnées. Le vérificateur relit indépendamment les références. Il enlève l’enroulement des contigs avant de découper et reconstruit chaque position parentale et chaque événement à l’aide de règles séparées du générateur.

Les **52 occurrences d’événements** ont été vérifiées dans les séquences émises et par leur effet sur la longueur. Elles comprennent 46 substitutions ACGT, une substitution vers N, trois insertions de 1, 2 et 2 pb et deux délétions de 1 et 3 pb. Les trajectoires d’édition ont une preuve par read et par événement dans le classeur QA. Les 10 fixtures, séparées du manifeste biologique, contiennent les entrées abstraites et les comportements à vérifier selon G1 ou le contrat natif pertinent. Elles documentent aussi les entrées invalides et l’écart possible à une norme souhaitée. Leur statut est `NOT_RUN`.

## Qualités, trimming et information retenue

Les qualités sont déterministes en Phred+33, avec fond Q40, bords, flanc ou zone ciblée dégradés à Q10 et un bras global Q2. Le contrat est celui de [R/trimming.R](../../../R/trimming.R) au cutoff 0,02 de [config/variant_calling.yml](../../../config/variant_calling.yml). Le générateur utilise une somme courante. Le vérificateur utilise des sommes préfixes décimales et le dernier minimum, avec tolérance 2⁻²⁶ et départage par longueur, puis première occurrence. Huit sentinelles indépendantes couvrent les sommes non positives, le reset à zéro et les égalités, y compris les frontières de tolérance.

| Contraste | Résultat vérifié |
|---|---|
| Bords faibles sur 100 pb | 88 pb retenues |
| Dégradation du flanc réel | 293 → 233 pb, perte exacte du flanc |
| Dégradation après la première contribution d’une chimère | 240 → 110 pb, parent mt et jonction entièrement éliminés |
| Dégradation au début de la chimère circulaire inversée | 220 → 195 pb, jonction à 45 et contributions retenues de 45 et 150 pb |
| Base Q10 interne dans un contrôle à 100 pb | Les 100 pb sont retenues |
| Q2 uniforme | 300 → 0 pb. Le read reste au manifeste et au FASTQ |

Le FASTA retenu contient les 50 séquences non vides. Trois sont sous 100 pb. La provenance brute des chimères reste distincte de l’information observable après trimming.

## Dépendances et corrections

La vue de dépendance reprend la sélection ciblée, son graphe historique intact et les unions nucléaires ou par alias. Les observables bruts et retenus informatifs sont comparés par égalité et reverse-complement canonique à v1 et entre reads v2. Les témoins à qualité contrastée qui partagent une séquence gardent leur lien. La comparaison nucléaire cible les descendants modifiés, tronqués ou composants nucléaires de chimères, contre les 222 fenêtres et observables nucléaires disponibles et les autres descendants pouvant changer de bloc. Les vues identiques de même parent partagent la vérification. Le filtre conservateur de 8-mers reprend la borne du rapport de sélection. Les candidats restants sont examinés avec le même algorithme local à deux barèmes, sur les deux brins, avec G90/L95 inchangés. Cette recherche démontre les liens trouvés dans son périmètre. Elle ne certifie pas l’absence de toute parenté.

Dans le lot final, 18 vues nucléaires distinctes à contrôler ont donné 4 089 paires pertinentes, dont 741 après filtre. La QA retrace 18 relations d’égalité ou RC entre reads ou groupes historiques. Les unions laissent 4 blocs dans le cœur développement et 12 blocs distincts dans le cœur test, sans composant commun.

L’essai à 52 reads a révélé quatre témoins G90 reliant l’ajout `D:COMP100` à des contextes ou observables v1, dont 78/84 matches avec `V1_HIT_10` et 89/98 avec `V1_RAW_003`. La recette ajoutée a été retirée avant la sortie finale. Les témoins rejetés sont conservés en QA, et le test de frontière du même parent subsiste. Le lien actif L95 de `D:COMP` vers `MAF_2336_Dloop_1` propage une exposition à un bloc de développement. Les trois reads de ce bloc restent en développement exposé. Les cinq reads ayant un alias exact en v1 relèvent des contrôles ou défis mitochondriaux. Aucun rattachement bloquant au test n’a subsisté dans la seconde passe. La correction de lecture d’une ligne vide terminale de rCRS est consignée en QA.

## Compétition et préparation de la référence

Les trois recettes de compétition retenues partent de chemins candidats documentés. Le noyau test avec gaps comporte 15 substitutions. Sur ces chemins modèles, il donne des S32 de 318 côté mt et 316 côté nucléaire, pour des identités de 93,67 % et 93,56 %. Le bras flanqué utilise les mêmes éditions et ajoute 60 pb nucléaires contiguës. La couverture du chemin mt modèle passe alors à 233/293, avec S32 mt 318 et nucléaire 436. Le classeur QA enregistre les compteurs recalculés. La future référence devra rechercher les alternatives et caractériser le domaine de négativité. Cette mission n’attribue aucune classe opérationnelle. Le statut machine `REFERENCE_NOT_YET_ESTABLISHED` signale une référence à construire, sans conclure à la non-adjudicabilité.

Les séquences sont disponibles pour la future référence indépendante avec C1-P, C0 secondaire, S32 et les règles structurelles G1. Le statut indique la réussite de la construction et de sa QA, avec G2 à établir séparément.

## Reproduction et fichiers

Scripts dédiés dans [benchmark/scripts/identity_numt_v2](../../scripts/identity_numt_v2/). Depuis la racine, avec Python, openpyxl et Biopython 1.88 :

```bash
out=benchmark/reports/identity_numt_v2_construction_01
PYTHONDONTWRITEBYTECODE=1 python benchmark/scripts/identity_numt_v2/prepare.py "$out"
python benchmark/scripts/identity_numt_v2/generate.py "$out/recipes.jsonl" "$out"
PYTHONDONTWRITEBYTECODE=1 python benchmark/scripts/identity_numt_v2/verify.py "$out"
```

`prepare.py --include-rejected-qa` peut reproduire dans un dossier temporaire séparé l’essai à 52 reads. Le vérificateur y signale le blocage et écrit les preuves QA. Les empreintes de référence et des artefacts, avec versions d’outils, figurent dans [provenance.json](provenance.json). [recipes.jsonl](recipes.jsonl) consigne les recettes et événements. [manifest.jsonl](manifest.jsonl) donne les états mesurés et la décision finale d’allocation. [raw.fastq](raw.fastq) porte les séquences et Q. [retained_expected.fasta](retained_expected.fasta) porte les fragments non vides. [fixtures.jsonl](fixtures.jsonl) conserve le contrat des 10 cas. JSONL est la table canonique légère des structures imbriquées. Les fichiers XLSX servent à la revue.

Une reconstruction dans un dossier temporaire a reproduit à l’octet près les recettes, les fixtures et les deux fichiers de séquences. Le manifeste avant QA a été comparé champ par champ au manifeste final, qui ajoute les décisions de dépendance.

[Manifeste XLSX](IDENTITY_NUMT_V2_READ_MANIFEST.xlsx) · [Contrôles et allocations XLSX](IDENTITY_NUMT_V2_CONSTRUCTION_QA.xlsx)

CONSTRUCTION_QA_COMPLETE_READY_FOR_REFERENCE
