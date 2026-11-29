# Identity/NUMT v2 — protocole G1 final allégé

Version G1-LEAN-01. Base décisionnelle : validation explicite V01–V06 dans la conversation de la présente mission (U03), complétant G1-F02. **Validation méthodologique interne G1 close ; aucune autorisation d’implémentation ou d’évaluation.** Une coordination unique est acceptable. Aucune signature additionnelle ni séparation administrative des équipes n’est requise. Le registre XLSX consigne la portée exacte des décisions ; les documents F02 demeurent historiques et inchangés.

## 1. Cible de l’article et unités

Le benchmark est synthétique, post-base-calling. **A** décrit la provenance de construction (`mitochondrial_origin`, `nuclear_origin`, `chimeric_origin`), les événements connus et ce qui reste observable après trimming. Un alias de séquence peut rendre la provenance non identifiable ; aucune conversion des classes en prédiction d’origine ni accuracy de provenance n’est autorisée. **B-référence** mesure la concordance à une référence opérationnelle conventionnelle construite sans les sorties finales du pipeline. **B-contrat** mesure séparément conformité logicielle, robustesse, producteurs et agrégation. Les noms et marges hérités ne sont pas des seuils biologiquement validés ; l’indépendance revendiquée concerne les preuves et le gel de référence.

Aucune revendication de validation Sanger/AB1, d’hétéroplasmie ou de détection clinique des NUMTs. V1 reste 800 reads, 420 accords, accuracy 0,525, macro-F1 NA, sans recalcul ; diagnostic/régression seulement.

Le read est observé ; le bloc de dépendance est l’unité principale de partition, de pondération et, si pertinent, de rééchantillonnage. Les éditions, orientations, qualités et copies restent liées à leurs sources. Le sujet synthétique est secondaire : il réutilise des reads, sans nouveau dénominateur biologique. Une analyse de sujets multi-blocs regroupe leurs dépendances ; à défaut, elle reste descriptive ou un test déterministe d’agrégation sans IC d’indépendance.

## 2. Conventions de référence retenues

**Support.** L est la longueur après trimming. Sur un chemin reconstruit, M compte les paires ACGT identiques, X les différentes, A les paires avec au moins une ambiguïté, K_i/K_d les bases insérées/délétées. `P=M+X`, `T=P+A+K_i+K_d`, `I=M/T`, `B=P+A+K_i`, `C=B/L`. Les clips restent dans L, hors B/T ; dénominateurs nuls indéfinis. Pas de double comptage ni somme d’HSP incompatibles ; tout saut cible doit être reconstruit comme événement ou structure.

**C1-P principale : L≥100, P≥100 et I≥0,80**, sans seuil minimal de C. C’est un support conventionnel de similarité, sans preuve d’ascendance ou de provenance. **C0 secondaire : L≥100, B≥100, C≥0,50 et I≥0,80.** C1-M n’appartient pas au protocole principal ; toute sensibilité additionnelle doit répondre à une question utile, décidée avant test.

**Présence et négativité.** Un hit natif, une homologie documentée, un support C1-P et une recherche complète sont des faits distincts. `QUALIFIED_SUPPORT` exige les propriétés C1-P indépendamment vérifiées. `NEGATIVE_METHOD_BOUNDED` est admissible si les recherches indépendantes déclarées sont caractérisées et achevées, sans support C1-P : conserver référence/contigs/empreintes, méthodes/versions/paramètres, masquages/caps pertinents, preuve de complétion et contrôles ciblés de sensibilité. Les contrôles doivent couvrir partiels/divergents/répétitions et supports faibles en score ; un certificat exhaustif n’est pas imposé. `NEGATIVE_CERTIFIED_IN_DOMAIN` reste réservé à une véritable preuve exhaustive du domaine déclaré. `UNKNOWN_SEARCH` couvre recherche absente, échouée, tronquée ou non caractérisée ; jamais « absent ». Un PAF vide ou deux heuristiques terminées ne prouve pas l’absence universelle. Toute conclusion « only » ou « unmapped » reste relative aux références/méthodes ; une preuve ne portant que sur C1-M ne suffit pas pour C1-P.

**S32 autonome :** `S32=2M−8X−A−Σ_g min(12+2k_g,32+k_g)`, k_g≥1 pour chaque run maximal I/D. Ambiguïtés, dont N=N : −1 et aucun crédit M ; pas de pondération Phred. Clips libres, gaps représentés pénalisés, pas de remise d’homopolymère ni bonus terminal ; reconstruire un gap circulaire avant de le compter. Deux runs distincts ne deviennent pas une seule ouverture. S32 n’est pas AS natif : le désaccord manuel/code minimap2 2.31 (32/24) demeure documentaire et ne renseigne pas le coût effectif du binaire Kaggle.

Qualifier avant de sélectionner au score. Dans un cadre comparable, retenir les meilleurs chemins qualifiés et ex æquo, ainsi que les alternatives pertinentes pour les champs/structures. Déclarer modes local/semi-global et extrémités ; comparer les cadres séparément s’ils ne sont pas équivalents. Un chemin optimal non qualifié n’élimine pas un chemin C1-P de score inférieur. Un label ponctuel exige invariance sur les explications et métriques admissibles ; sinon statut partiel/non adjudicable. Aucun NA artificiel ne contourne le score.

Trois sentinelles analytiques suffisent à fixer le point critique : L=100, 80M+20X donne P=100, I=0,80, S32=0 ; L=150, 90M+20X donne P=110, I=9/11, S32=20 ; L=100, 81M+19X+1D donne P=100, I=81/101, S32=−4. Tous passent C1-P : S32 seul ne peut nier leur support. Les autres frontières utiles sont ciblées au contrôle K04, sans générer de reads dans cette mission.

**Complexité.** Après la priorité L<100, exiger au moins deux segments à I≥0,80, chacun avec `U_i=|R_i privé des R_j des autres segments retenus|≥50` positions query appariées ACGT résolues exclusives ; chevauchement des intervalles query ≤10 pb dans le noyau. R_i inclut matches et mismatches ; 50 est un seuil structural distinct du support P≥100. Exiger nécessité topologique après normalisation : aucune explication simple admissible ne couvre les mêmes ancrages complémentaires. Un long gap collinéaire, des homologues superposés ou plusieurs primaires ne suffisent pas. Une chimère de construction reste un objet A, pas automatiquement une classe complexe B.

Fusionner un split circulaire seulement si référence/brin, ordre query, progression cible déroulée et consommations sont compatibles, sans double compte ni tour supplémentaire non déclaré. Les tags parentaux sont des indices, pas un oracle. Une explication simple et une complexe encore valides donnent un statut non ponctuel. Un cas hors noyau 50/10 n’est ni supprimé ni décrété simple. La règle actuelle du producteur (« plusieurs primaires », exception circulaire, tags/scores) reste un objet B-contrat séparé.

## 3. Neuf classes, priorité et inconnus

Pour chaque explication admissible, ordre **longueur → structure → présence → comparaison**, puis vérifier l’invariance de la classe. L’absence de preuve de complexité ne prouve pas la simplicité ; une structure indécise ne doit pas être sautée pour forcer « only ».

1. `too_short_to_interpret` : L<100, L=0 inclus, sans besoin de recherche d’alignement.
2. `complex_alignment` : L≥100 et nécessité topologique établie.
3. `unmapped_both` : simplicité étayée, deux négatifs recevables relatifs aux méthodes.
4. `mt_only_detected` : support C1-P mt, simplicité et négatif nucléaire recevable.
5. `nuclear_only_detected` : support C1-P nucléaire, simplicité et négatif mt recevable.
6. `competitive_mt_nuclear` : deux supports simples et proximité ci-dessous.
7. `mitochondrial_preferred` : deux supports simples, non proches, préférence mt seule.
8. `nuclear_preferred` : deux supports simples, non proches, préférence nucléaire seule.
9. `uncertain` : deux supports simples, preuves suffisantes, ni proximité ni préférence exclusive, issue stable.

Avec Δ=mt−nucléaire, proximité : |ΔI|≤0,01 ET |ΔC|≤0,10 ET |ΔB|≤50 ET |ΔS32|≤50. Préférence mt : `(ΔI≥0,02 et ΔC≥−0,10)` OU `(ΔC≥0,20 et ΔI≥−0,01)` OU `(ΔB≥100 et ΔI≥−0,01)` OU `(ΔS32≥100 et ΔI≥−0,01)` ; nucléaire par changement de signe de tous les deltas. Bornes incluses ; une seule préférence doit être vraie. Les deux préférences vraies ou aucune, hors proximité, donnent `uncertain`. Ces marges conventionnelles ne sont pas optimisées sur test.

`ADJUDICATED` : classe unique étayée/invariante ; `PARTIALLY_ADJUDICABLE` : ensemble fini utile ; `NON_ADJUDICABLE` : preuve insuffisante ; `INVALID_INPUT` : défaut déterministe de construction/entrée. Ces statuts ne sont pas des classes. Inconnus de recherche, score ou structure ne sont pas convertis en `uncertain`. Les cas partiels ne donnent aucun accord ponctuel primaire.

## 4. Design anti-fuite et budget flexible

Sources publiques versionnées, coordonnées, orientations, parents, événements et empreintes définissent la construction. Les liens durs comprennent même parent/famille NUMT, fenêtres sources chevauchantes du même contexte, éditions, copies Q, alias exacts/reverse-complements, parents de chimères et G90 vérifié. Un assemblage commun ne relie pas tous ses loci.

**G90** : chemin cohérent sur un des deux brins, I≥0,90, au moins 80 % de la séquence la plus courte appariée en bases résolues et au moins 80 paires ; si la plus courte fait <80 pb, appariement résolu complet. Une parenté documentée prévaut sous les seuils. **L95** : ≥50 paires résolues à I≥0,95, alerte à résoudre avant partition. Dépendance étayée → lien dur ; motif court avec contexte distinct établi → non-arête motivée ; doute → union conservatrice. Résoudre les cas objectivement décidables automatiquement ; aucune obligation de deux avis humains pour une non-arête. Une exception ambiguë qui changerait la généralisation exige une justification scientifique ou reste regroupée ; pas de masquage servant de dispense.

Composants connexes indivisibles, exposition v1 transitive vers développement/régression, jamais nouveau test indépendant. Inclure liens de parents de chimères et contrôler collisions après transformations : duplication informative retenue L≥100 → même composant ; observable vide/non informatif commun ne suffit pas à relier tous les parents. Les liens bruts/source restent valables à toute longueur. MT-CYB/D-loop ne sont pas neufs par changement d’ID.

La partition utilise des IDs/ordres stables et une règle ou graine déclarée avant test, sans prédictions du pipeline. Aucun seuil n’est ajusté pour obtenir un nombre de composants. M vise 30 blocs (10 développement/20 test), 96 templates, 288 variantes canoniques distinctes et 1 728 reads (576/1 152), sans faisabilité ni puissance garanties. Les facteurs nominaux 3 variantes ×3 Q ×2 copies de F02 expliquent le budget ; ce ne sont pas des obligations supplémentaires. Si nécessaire, réduire portée/budget ou différer. Les quotas régionaux/difficulté, 24 sujets ou l’instanciation des 60 types ne sont pas imposés par cette validation.

Qualités contrôlées, événements effectivement vérifiés et exemples pertinents de longueur, orientation, région, indels, supports partiels et structure suffisent à définir la diversité utile à l’article. Fixer les instances et facteurs réels avant gel ; aucun scénario n’est choisi selon une classe ou réussite prédite. Séparer cœur biologique, défis ciblés et fixtures logicielles ; un modèle stochastique élargi n’est pas ajouté sans besoin scientifique distinct.

## 5. Contrôles proportionnés et gouvernance

Les cas objectivement résolus sont reconstruits et adjudiqués automatiquement. Conserver un vérificateur indépendant du générateur pour les invariants essentiels. La référence ne lit pas les sorties finales évaluées. Une même personne peut coordonner les opérations : **séparation effective et temporelle**, référence constituée et gelée avant ouverture des prédictions test, conservation de l’état gelé et absence de modifications pilotées par ces sorties. Si des fonctions sont cumulées, le dire ; ne pas revendiquer une adjudication humaine indépendante inexistante.

La revue humaine intervient seulement sur une ambiguïté scientifique ayant un effet important sur une conclusion ou sur la validité et qu’il est utile de résoudre. Un avis pertinent et sa preuve peuvent suffire ; avis supplémentaires facultatifs si nécessaires, aucun circuit imposé à deux experts/arbitre. Conserver le statut partiel/non adjudicable si le doute persiste. Ni quota humain aléatoire ni consensus forcé.

Chaque contrôle indispensable a un résultat utile et une conduite d’échec ; aucun second circuit de QA identique n’est demandé.

| ID | Risque scientifique évité | Vérification minimale reproductible | Traitement minimal si échec |
|---|---|---|---|
| K01 — Construction | Origine/événements/Q déclarés mais absents ; mauvais trimming | Vérificateur indépendant : toutes séquences depuis sources+édits, orientation, longueur Q, Q finis/non négatifs, intervalles et séquences retenues, IDs ; conserver résultat compact | Avant gel corriger puis recontrôler seulement invariants affectés ; défaut majeur après gel → suspendre, sans exclusion silencieuse |
| K02 — Partition | Fuite par parent, homologue, alias ou v1 | Graphe avec preuve de liens, résolution L95, collisions brutes/RC/retenues et propagation v1 ; composants/allocation reproductibles | Union conservatrice, réduire M/portée ou reporter ; pas de coupe pour budget |
| K03 — Recherche de référence | Faux négatif par méthode incomplète ou faible score | Versions/paramètres/R déclarés, recherche indépendante caractérisée pour C1-P sur quelques contrôles ciblés, complétion par query et caps pertinents | UNKNOWN_SEARCH ; pas de label dépendant d’absence ; restreindre revendication/report si la référence devient insuffisante |
| K04 — Décision critique | Mauvais compteur, score, frontière ou topologie | Quelques cas ciblés : P/L=99/100/101, I autour de 0,80, S32 nul/négatif, gaps/clips/ambiguïtés, frontières ±50/±100, ancrages exclusifs et jonction circulaire ; vérifier alternatives décisives | Corriger vérification/référence avant gel ou statut non ponctuel ; pas d’ajustement sur test |
| K05 — Entrées/contrat | NA ou format invalide interprété comme absence | ID/L/flags, I/C dans [0,1], B dans [0,L], coordonnées/consommations et champs requis cohérents ; tests de champs critiques absents ; distinguer AS natif NA et S32 inconnu | Erreur ou abstention identifiable, comportement actuel rapporté séparément ; pas de conclusion biologique ; aucune correction production implicite |
| K06 — Gel indépendant | Vérité reconstruite selon les prédictions | Un manifeste/version de référence avec labels/statuts, paramètres, preuves essentielles et empreintes, conservé avant ouverture test ; journal technique de cet ordre | Contamination ou changement après ouverture : ne plus revendiquer test neuf ; version exploratoire ou nouvelle évaluation indépendante |
| K07 — Exécution | Référence/index/code non conformes, sorties perdues | À G3 vérifier identités/version/paramètres, référence/index réutilisable et complétion ; conserver commandes, retours, erreurs et sorties utiles | Reporter si incompatibilité ; compter les échecs sur le manifeste, sans les supprimer ; suspendre si intégrité globale non établie |
| K08 — Résultats | Pseudo-réplication et biais par omission d’inconnus/échecs | Tableau unique N inscrit/ponctuels/partiels/non adjudicables/échecs, classes et blocs ; accord + couverture, politique NA | Corriger le calcul/rapport en conservant le gel ; réduire la précision revendiquée, pas le dénominateur |

Les contrôles suivants sont **utiles seulement si leur bénéfice est proportionné**, sans constituer de nouveaux gates :

| Option | Risque / bénéfice attendu | Vérification reproductible si retenue | Si insuffisant |
|---|---|---|---|
| Avis scientifique ciblé | Ambiguïté matérielle pour l’article | Cas et preuves essentiels, question précise, conclusion motivée sans prédictions test | Partiel/non adjudicable, ou portée réduite ; pas d’avis multiples obligatoires |
| Bootstrap de blocs | Quantifier variabilité si assez de contextes | Rééchantillonner composants entiers ; graine et nombre de tirages conservés ; supports et fraction de métriques définies visibles | Valeurs par bloc et limites descriptives ; aucun IC artificiel |
| Sensibilités/modules secondaires | Tester une hypothèse concrète de robustesse, sujet ou convention | Question et contraste annoncés avant test ; réutiliser contrôles/appareillage existants ; pas de pooling au cœur | Omettre l’analyse sans effet sur le primaire ; ne pas substituer la meilleure convention |
| Préflight de ressources | Éviter un calcul voué à l’échec si RAM/compatibilité incertaines | Vérification ciblée hors test sur machine disponible ; réutiliser les preuves d’environnement inchangé | Reporter ou machine conforme ; pas de réduction opportuniste de référence |

Les preuves minimales sont : code/version, paramètres et références, sources/édits/Q, preuve de contrôles et recherches pertinentes, labels/statuts, manifeste et empreinte du gel. Réutiliser ces traces ; ni signatures multiples, ni responsables nominatifs par tâche, ni rapports QA doublés. Les décisions de cette conversation valent preuve méthodologique interne ; un commit ultérieur du chercheur peut compléter la traçabilité. Une éventuelle exigence externe concrète serait traitée séparément, sans en inventer aujourd’hui.

## 6. Résultats pour l’article

N est le manifeste test gelé, y compris L=0 et échecs ; N_adju les labels ponctuels, J les accords. Présenter **J/N_adju et N_adju/N ensemble**, avec partiels/non adjudicables, sorties absentes et raisons. Une erreur/sortie invalide sur label ponctuel compte comme désaccord (`execution_failure`). Les queries non vides envoyées aux aligneurs ne remplacent pas N.

Principal par blocs : `a_g=J_g/N_adju,g` quand N_adju,g>0 ; moyenne sur G+ blocs adjudicables. Couverture : moyenne `q_g=N_adju,g/N_g` sur tous les blocs, en affichant G0 sans label ponctuel. Publier aussi les ratios bruts. Pour les classes, `W_ab=moyenne sur G+ de n_gab/N_adju,g`, colonne des échecs incluse ; afficher les neuf classes, supports bruts, prédictions et blocs contributifs. Les classes absentes ne sont pas évaluées, pas cachées.

Politique F1 NA conservée explicitement : attendu nul → rappel/F1 NA ; prédit nul → précision/F1 NA, rappel 0 si attendu positif ; deux supports positifs et TP=0 → F1=0. Macro-F1 NA si une classe attendue soutenue a F1 indéfini ; une moyenne des seuls F1 définis n’est pas appelée macro-F1. Les ensembles partiels ne sont analysés qu’en compatibilité secondaire, pas comme accords ponctuels.

Les cibles 85 % de labels ponctuels et cinq blocs par classe sont **indicatives et non éliminatoires**. Si faibles, afficher couverture, supports et portée descriptive ; ne retirer aucun cas difficile et ne déclarer aucune précision garantie. Bootstrap/strates secondaires seulement si les effectifs apportent une information défendable ; avec trop peu de blocs, valeurs par bloc et limites, sans IC sur copies corrélées. Le nombre de tirages n’est pas une obligation fixe de 2 000. Si un bootstrap est utile, déclarer sa méthode, sa graine, ses tirages et ses métriques indéfinies avant l’analyse test. Ne pas choisir une stratégie d’analyse selon le taux d’accord test.

## 7. G2/G3, arrêt et première suite utile

**G1 est clos méthodologiquement en interne** sur les validations U03. Cela n’atteste aucune construction v2 ni réussite de G2/G3. Les méthodes exactes de recherche et domaines de chemins, les sources/blocs disponibles, les profils Q/instances réels et les ressources restent à établir lors des missions correspondantes. Le format exact erreur versus abstention du contrat souhaité n’est pas imposé par U03 : la règle acquise est un échec identifiable sans faux « absent » ; décrire le comportement actuel suffit pour cette portée, toute norme nouvelle étant explicitement distinguée.

**G2 :** construire et vérifier sources, séquences/Q, graphe/allocation et effectifs ; caractériser les méthodes indépendantes pour C1-P ; appliquer K01–K05 ; produire automatiquement labels/statuts résolus et les rares dossiers importants non résolus ; figer référence et plan d’analyse adapté aux blocs réellement disponibles. Si une propriété indispensable manque : union, UNKNOWN_SEARCH ou non-adjudicabilité ; différer le test indépendant si cela empêche la revendication visée. Aucun nouvel aval documentaire systématique des conventions déjà retenues.

**G3 :** vérifier K06–K07 et la cohérence du scoring sur contrôles hors test ; maintenir le gel de référence séparé des prédictions. Runner officiel reproductible, index existant vérifié réutilisable, machine compatible libre : Kaggle CPU possible sans formalité spécifique imposée. Préflight seulement si nécessaire. Une mission future doit être explicitement autorisée avant exécution.

Suspendre ou déclarer invalide l’évaluation indépendante en cas de fuite, vérité dépendante des prédictions, défaut majeur de construction/référence ou intégrité/gel non établis. Conserver traces et dénominateurs ; ne pas améliorer le résultat par relabellisation après ouverture. Une faible concordance sur une référence valide est un résultat scientifique, pas une cause de révision opportuniste.

**Première mission utile à autoriser : inventaire public ciblé des sources et faisabilité du graphe anti-fuite**, avec effectifs de composants non exposés et recommandation M/réduction/report. Livrable utile : une décision de faisabilité et un registre de preuves réutilisable, sans nouvelle ronde d’approbation des choix G1. Le mandat précisera les calculs alors autorisés ; aucun n’est effectué ici.
