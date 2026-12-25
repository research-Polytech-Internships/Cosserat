# Baxter balayant une table avec une tige souple : reconstruction SOFA

Reprise : dire « continue ». Lire d'abord « Étape courante ».

- Worktree : `/Users/yadagolo/travail/plugin/plugin.Cosserat/.worktree/baxter-rod-sweep`
- Branche : `scene/baxter-rod-sweep` (partie de `younes/devel` @ `e65be91`), poussée sur `origin` (`research-Polytech-Internships/Cosserat`,
  remote appelé `adagolo` jusqu'au 24/12/2026).
- Scène : `examples/python3/baxter_rod_sweep/`

## Étape courante

Scène d'origine terminée (E1 à E8). Branche `scene/baxter-realtime` : version temps réel, tutoriel, objets déformables et
scène médicale terminés, contrôles réussis.
Branches suivantes, locales : `scene/baxter-threaded` (physique et affichage dans deux threads), puis
`scene/baxter-contact-solvers` (scènes avec le solveur du plugin `ContactSolvers`).

## Commandes

Depuis `examples/python3/baxter_rod_sweep/` (aucune compilation nécessaire, rien de nouveau en C++) :

    source tools/sofa_env.sh
    # interactif
    SOFA_ROOT="$SOFA_PREFIX/sofa-build" "$SOFA_PREFIX/sofa-build/bin/runSofa" --noautoload -l SofaPython3,SofaGLFW -g glfw -a baxter_rod_sweep.py
    # Avec les panneaux de SOFA (graphe de scène, journal...) et le même rendu :
    SOFA_ROOT="$SOFA_PREFIX/sofa-build" "$SOFA_PREFIX/sofa-build/bin/runSofa" --noautoload -l SofaPython3,SofaImGui -g imgui -a baxter_rod_sweep.py
    # version 2 (tige avec Frames2StrainCosseratMapping) : remplacer baxter_rod_sweep.py par baxter_rod_sweep_v2.py
    # contrôles sans affichage (~30 s et ~10 s)
    BAXTER_VISUALS=0 sofa_batch 4751 tools/check_sweep.py
    BAXTER_SCENE=baxter_rod_sweep_v2 BAXTER_VISUALS=0 sofa_batch 4751 tools/check_sweep.py
    BAXTER_VISUALS=0 sofa_batch 1001 tools/check_rest.py
    # 96 images PNG, aux instants du GIF (~80 s)
    BAXTER_RECORD=<dossier> sofa_offscreen 4000 baxter_rod_sweep.py

### Après un clone

Les maillages générés ne sont pas dans git ; les recréer avant le premier lancement, depuis la racine du plugin :

    python3.14 -m venv .venv-assets
    .venv-assets/bin/pip install trimesh==5.2.6 pycollada==0.9.3 numpy==2.5.5 scipy==1.18.1 networkx==3.7 lxml==6.2.1
    .venv-assets/bin/python examples/python3/baxter_rod_sweep/tools/urdf_to_sofa.py

Régler aussi `SOFA_PREFIX` (chemin de l'environnement de SOFA) avant `source tools/sofa_env.sh`.

## Phase 0 : la scène du GIF

`docs/images/hero.gif` : 96 images, 12 i/s, 8 s, 720x450. « Baxter sweeping a soft rod across a table ».
C'est la scène `baxter_deformable`, trajectoire `sweep_far` (choix par défaut).

- Robot : Baxter (torse et piédestal fixes, tête, deux bras de 7 axes), angles articulaires imposés.
- Tige bleue : L = 1,2 m, r = 0,01 m, E = 1e6 Pa, nu = 0,5, rho = 1000 kg/m3, amortissement 1e4 Pa.s,
  droite au repos, sans cisaillement. Encastrée dans la pince droite, bout soudé à la pince gauche.
- Table : plateau 0,4 x 0,7 x 0,04 m centré en (0,65 ; 0 ; 0,73), surface z = 0,75 m, 4 pieds ; sol z = 0.
- Objets libres : cuboïde orange 0,1x0,1x0,2 m (0,05 kg), bloc vert 0,12x0,06x0,06 (0,3024 kg),
  boîte bleue r 0,035 h 0,12 (0,3 kg), sphère rouge r 0,07 (0,1796 kg), cône jaune r 0,045 h 0,12 (0,2545 kg).
- Contact (valeurs publiées ; voir « Décisions » pour le frottement tige/objets) : frottement 0,5 ; roulement et pivotement 5e-4 ; compliant (1e5 N/m, 300 N.s/m) ; pas 2 ms.

Déroulé observé (image du GIF, temps à 12 i/s) :

| Image | t (s) | Mouvement |
|---|---|---|
| 0-6 | 0-0,5 | repos, tige en U pendante au-dessus des objets |
| 16-24 | 1,3-2 | mains hautes, tige ramenée vers le robot |
| 32-40 | 2,7-3,3 | mains écartées et abaissées, tige derrière les objets |
| 48-56 | 4-4,7 | la tige pousse la sphère, puis le bloc, le cuboïde et la boîte |
| 59-64 | 4,9-5,3 | la sphère tombe du bord avant |
| 68-71 | 5,7-5,9 | bloc, cuboïde et boîte tombent ; la tige passe par-dessus le cône |
| 72-80 | 6-6,7 | bout de course ; le cône reste debout sur la table |
| 88-95 | 7,3-7,9 | relevage |

Hypothèses : GIF en temps réel, coupé avant le retour à la pose de départ ; robot infiniment raide
(angles imposés, comme dans la source) ; pas de contact robot/objets.

Données reprises de SoroSim++ (description seulement, aucun code de simulation) : URDF, `.world`, angles de
départ, points de passage et durées de `sweep_far`, caméra. `start_state.txt` sert seulement de référence
de comparaison pour la forme de la tige.

## Composants

| Besoin | Composant existant | Origine |
|---|---|---|
| Bras et tête | `KinematicChainMapping` (arbre, q -> Rigid3) | Cosserat |
| Tige | `CosseratFramesForceField` (inconnues : poses des nœuds) | Cosserat |
| Amortissement de la tige | `rayleighStiffness` = 3 eta/E = 0,03 s (`damping` est une viscosité de cisaillement) | SOFA |
| Pinces -> tige | nœuds extrêmes imposés (`FixedProjectiveConstraint` + vitesse du contrôleur) | SOFA |
| Contact, frottement | `FreeMotionAnimationLoop`, solveur de contraintes, modèles ligne/point/triangle/sphère | SOFA |
| Masse des objets | `RigidBodyMass` (`UniformMass` applique l'inertie selon les axes du monde) | Cosserat |
| Frottement par paire | `RuleBasedContactManager` | SOFA |
| Rendu | `OglModel`, `LightManager`, `DirectionalLight`, `OglShadowShader` avec `shaders/lighting.*` | SOFA |

Nouveau composant ou plugin : aucun. `build_sofa` n'a donc pas été lancé ; les sources de SOFA sont intactes.

## Plan

Chaque étape est close par un VALIDÉ d'un sous-agent indépendant.

- [x] E1 Assets et conversion URDF -> JSON + OBJ. Réussite : tous les maillages du robot convertis ; la
      cinématique directe du JSON égale celle d'un lecteur URDF indépendant à 1e-6 près.
- [x] E2 Robot dans SOFA. Réussite : chargement sans erreur ; poses des segments égales à la cinématique URDF
      (< 1e-6 m) au départ et le long de la trajectoire.
- [x] E3 Tige à l'équilibre entre les pinces. Réussite : équilibre stable ; écart à la forme de référence
      < 1 cm ; convergence en nombre de nœuds.
- [x] E4 Trajectoire complète sans contact. Réussite : bouts de tige sur les pinces (< 0,1 mm), pas de
      divergence, allure des images clés.
- [x] E5 Table et objets seuls. Réussite : 2 s au repos, dérive < 1 mm, pénétration < 1 mm.
- [x] E6 Scène complète. Réussite : sphère, bloc, cuboïde et boîte tombent du bord avant, cône debout
      sur la table, ordre et instants proches du GIF (± 0,3 s).
- [x] E7 Rendu : caméra, couleurs, ombres. Réussite : planche comparative GIF / SOFA.
- [x] E8 Validation finale et rapport des écarts.

## Décisions

- **Frottement tige/objets calé à 0,25** au lieu du 0,5 publié. Avec 0,5 la tige pousse le cône hors de la table.
  Plage utilisable : 0,2 (ordre des chutes boîte/bloc parfois inversé, ou bloc resté sur la table) à 0,3 ; à 0,35 le
  cône tombe. À 0,25 le résultat résiste à un pas de 1 ms, aux distances d'alarme 15 mm et de contact 1 mm, à des
  décalages des objets de 2 à 5 mm, à +10 % sur les masses ou sur E. Le maintien du cône est donc calé, pas prédit.
  Explication plausible, non prouvée : la source borne le frottement par la force normale du pas précédent.
- Tige : amortissement `rayleighStiffness` 0,03 s ; nœuds extrêmes imposés par le contrôleur.
- Contact : `LocalMinDistance`, alarme 12 mm (un objet qui tombe parcourt 8 mm par pas), contact 0,5 mm ; solveur à
  1e-8 (à 1e-6 les objets posés rampent). Sphère maillée : `SphereCollisionModel` ne transmet pas de couple.
- L'image n du GIF montre t = n/12 + 0,06 s ; l'enregistreur utilise le même décalage.
- Vue : l'interface recadre la caméra au démarrage puis relit `baxter_rod_sweep.py.view`. Lumière mesurée sur l'ombre
  de la table ; sol de 40 m comme dans le GIF.
- Ombres : pour une lumière directionnelle, les shaders de SOFA comparent une distance à une profondeur et ne
  projettent presque aucune ombre. La scène fournit son shader, sans toucher à SOFA.

## Ressources téléchargées

| Ressource | Emplacement | URL | Licence |
|---|---|---|---|
| `baxter_deformable.urdf`, `.world`, `start_state.txt` et données de la scène | `assets/urdf/` | https://github.com/GVSRobotics/sorosimpp @ 7fcf5cd7af5133cf925ffdd67ad27b5a83032ba5 | BSD-3 (`LICENSE.sorosimpp`) ; URDF Baxter © Rethink Robotics, BSD-3 |
| 11 maillages DAE | `assets/meshes_src/` | https://github.com/RethinkRobotics/baxter_common @ 6c4b0f375fe4e356a3b12df26ef7c0d5e58df86e | BSD-3 (`LICENSE.baxter_common`) |
| GIF de référence (dix images reprises dans `doc/comparison.png`) | non copié | dépôt sorosimpp, `docs/images/hero.gif` | BSD-3 |

`assets/generated/` est produit par `tools/urdf_to_sofa.py` et `tools/compute_rod_start.py`.

## Paquets Python

Environnement `.venv-assets/` (Python 3.14.10, version de SofaPython3), utile seulement à la conversion et aux contrôles
hors SOFA : trimesh 5.2.6, pycollada 0.9.3, yourdfpy 0.0.60, numpy 2.5.5, scipy 1.18.1, lxml 6.2.1, networkx 3.7,
shapely 2.2.0, rtree 1.4.1, manifold3d 4.0.0, embreex 4.4.0.post1, mapbox_earcut 2.1.0, vhacdx 0.1.1, pillow 13.0.0,
six 1.17.0, svg.path 7.1, jsonschema 4.26.0, jsonschema-specifications 2025.9.1, httpx 0.29.0, httpcore 1.0.9,
h11 0.16.0, anyio 4.16.0, attrs 26.1.0, certifi 2026.11.20, charset-normalizer 3.5.3, colorlog 6.12.0, idna 3.22,
python-dateutil 4.0.0, referencing 0.37.0, rpds-py 2026.9.1, typing_extensions 4.16.0, tzdata 2026.6, xxhash 4.1.0.

## Version 2 : `baxter_rod_sweep_v2.py`

Même scène ; l'élasticité de la tige passe par `Frames2StrainCosseratMapping` puis `BeamHookeLawForceField`
(`add_strain_elasticity` dans `rod.py`) au lieu de `CosseratFramesForceField`. Même modèle discret : écart avec la
version 1 de 1,5e-9 mm avant contact, 1,2 mm au plus sur la tige ensuite ; mêmes objets tombés, mêmes instants.
SOFA n'applique le mapping qu'en fin de pas alors que les pinces bougent au début : `EndStrains` met à jour les
déformations des deux éléments d'extrémité (sans lui : 34 mm d'écart et 70 % d'étirement apparent).
Le mapping n'a pas de raideur géométrique (`applyDJT`) et l'écrit une fois dans le journal. La branche
`mapping/frames2strain-geometric-stiffness` l'ajoute (`geometricStiffness`, désactivée par défaut). Ne pas l'activer
dans cette scène : avec l'amortissement proportionnel à la raideur (0,03 s), la simulation diverge vers 0,86 s.
Désactivée, les trajectoires sont identiques au bit près à celles du mapping d'origine.

## Version temps réel : `baxter_rod_sweep_rt.py`

Mesures du 24/12/2026 (Apple M1 Pro, SOFA Release ; variations de 30 % d'un lancement à l'autre) ; × = durée de calcul / durée simulée.

| | Départ (`baxter_rod_sweep.py`) | Temps réel |
|---|---|---|
| Physique seule | ×3,5 | ×0,37 |
| Avec affichage simple (`-g glfw`, fenêtre cachée) | ×8,6 (au repos, avant le balayage) | ×0,6 à 0,8 ; ×1,0 à 1,3 pendant le balayage |
| Avec les panneaux (`-g imgui`) | non mesuré | ×0,9 ; ×1,1 à 1,4 pendant le balayage |

Où passait le temps, pour un pas de 2 ms : 7,0 ms de physique (solveur de contraintes 49 %, collision 18 %, mouvement
libre 10 %, contrôleur Python 8 %, matrice de compliance 6 %) et environ 10 ms d'affichage : l'interface dessine une image
par pas, et les 400 000 triangles du robot étaient recalculés à chaque fois, torse immobile compris.

| Levier | Effet |
|---|---|
| Physique dans un nœud enfant, 5 pas par image (`Substeps`) | affichage payé une fois tous les 5 pas |
| Maillages du robot réduits à 10 %, torse non mappé (`tools/lighten_meshes.py`) | environ 9 ms -> 1 ms par image (estimé) |
| Maillages de contact des objets ronds allégés | 291 -> 99 lignes de contrainte au repos ; physique / 2 |
| Pas de 5 ms, tolérance 1e-6 | dérive des objets posés : 0,5 mm en 3,4 s |
| Collision et mouvement libre en parallèle, systèmes en parallèle | -15 % |
| Cinématique du robot vectorisée (`BaxterTree.forward`) | 192 -> 25 µs par appel |

Distance d'alarme portée à 22 mm : à 5 ms, un objet qui tombe parcourt 19 mm par pas. `check_sweep` réussit :
`BAXTER_SCENE=baxter_rod_sweep_rt BAXTER_VISUALS=0 sofa_batch 378 tools/check_sweep.py`. L'avertissement « A
FreeMotionAnimationLoop must be in the scene » est sans objet : la boucle est dans le nœud `physics`.
`fast_simplification` 0.2.0 ajouté à `.venv-assets`. Après un clone, lancer aussi `tools/lighten_meshes.py`.

### Solveur creux : `SparseGaussSeidelConstraintSolver` (plugin ContactSolvers)

Hérite de `BlockGaussSeidelConstraintSolver` et saute les zéros de la matrice de compliance (65 à 79 % avec plusieurs
objets). Mêmes forces au bit près sur les scènes rigide, molle et du foie ; résolution 6 à 8 fois plus rapide avec
plusieurs objets, 3 à 4 fois sur le foie. Il est dans un plugin à part, `/Users/yadagolo/travail/plugin/ContactSolvers`,
qui ne dépend que de SOFA. Les scènes le chargent s'il est compilé, sinon elles gardent le solveur de SOFA.

### Physique et affichage dans deux threads : `baxter_rod_sweep_threads.py` (essai)

`threads/build.py` compile un module qui avance la physique sans le verrou Python. Limites : les panneaux ne montrent ni
ne réinitialisent la physique ; rechargement de la scène non testé.

Avec les panneaux, sans horloge, moyenne puis pire demi-seconde :

| Scène | Solveur de SOFA | Solveur creux |
|---|---|---|
| Rigide, un thread | ×0,77 ; ×1,22 | ×0,72 ; ×1,07 |
| Rigide, deux threads | ×0,55 ; ×0,92 | ×0,53 ; ×0,80 |
| Objets mous (6,4 s) | ×1,82 ; ×3,32 | ×1,49 ; ×2,45 |
| Foie | ×0,80 ; ×1,09 | ×0,79 ; ×1,02 |

Pistes restantes : scène rigide, la détection de collision (environ 40 % du pas) ; objets mous, le calcul de la
compliance dans `SparseLDLSolver` (environ 60 %), fait ligne par ligne avec des produits scalaires simples.

## Tutoriel

`tutorial/` : douze scènes, chacune n'ajoute que son sujet ; guide dans `tutorial/README.md`. Contrôle de chaque étape :
`tools/check_tutorial.py` (12 sur 12).

## Objets déformables : `baxter_soft_objects.py`

Mêmes robot, tige et trajectoire ; les cinq objets sont des solides éléments finis (`TetrahedronFEMForceField`,
E = 20 kPa, nu = 0,4, 45 à 125 nœuds), maillés par `soft_bodies.py`. Contrôle : `tools/check_soft.py`.

- Sphère, cuboïde et boîte tombent, le cône reste ; le bloc s'arrête au bord de la table. Avec des maillages plus fins
  (45 à 343 nœuds) il tombait : ce résultat dépend du maillage.
- `LocalMinDistance` ne garde que les points saillants : les faces planes traversaient le sol. Corrigé par
  `angleCone` = 0,3, et par un `PlaneForceField` sous le sol pour les arêtes qui le frappent à 4 m/s.
- Pas temps réel : ×1,3 à 1,6, et ×3 à 4 pendant le balayage (avec affichage). Le coût est la matrice de compliance.

## Scène médicale : `baxter_liver_retraction.py`

Suspension d'un foie : la bande passe sous le lobe libre, le soulève de 5,5 cm, le tient 2 s et le repose. Une marque sur
le champ, cachée au départ, devient visible depuis la caméra. Contrôle : `tools/check_liver.py` (0 %, 100 %, 0 %).

- Foie : maillage d'exemple de SOFA (`share/mesh/liver.msh`, 181 nœuds), 19 cm, 1,05 kg, E = 10 kPa, nu = 0,45. Ordres de
  grandeur, pas des valeurs calées ; attaches simplifiées. Démonstration, pas un simulateur chirurgical.
- Réglages choisis par essais : portée 0,95 à 1,0 et levée 0,17 à 0,19 rad vérifiées. Au-delà, la bande glisse derrière
  l'organe ou écrase des tétraèdres.
- Vitesse avec affichage : ×0,96 en moyenne, ×1,4 au plus sur une demi-seconde.
- Essayé puis écarté : pousser le bord du lobe (la bande pince la base et retourne des éléments).

## Journal

- 2026-12-24 : phase 0 et plan ; E1 à E6 validées par des sous-agents indépendants ; rendu E7 et validation finale E8.

## Problèmes ouverts et limites

- Ombres absentes environ un lancement sur cinq, dans les deux interfaces (défaut manqué lors de la validation finale) :
  `DirectionalLight::computeOpenGLModelViewMatrix` (SOFA, `Light.cpp`) n'initialise pas `mat[3]`, `mat[7]` et `mat[11]`.
  Contourné dans `panel_view.py` et `shaders/lighting.vert` : 32 lancements sur 32 corrects, dont 6 avec des nan.
  Correctif de SOFA : `patches/sofa-light-modelview-matrix.patch` (`DirectionalLight` et `SpotLight`), appliqué le
  24/12/2026 aux sources locales (branche `addMatrix_Btd`, non commité) et compilé avec `build_sofa`. Sans le
  contournement : 32 lancements sur 32 corrects. Le contournement reste, pour les SOFA sans ce correctif.

- Interface à panneaux (`-g imgui`) : les lumières de SOFA mémorisent à l'initialisation le tampon où revenir après
  la carte d'ombres, avant que l'interface ne crée le sien ; la vue 3D restait vide. `panel_view.py` les réinitialise
  à la première image. `--offscreen` est ignoré par cette interface.

- `.worktree/` n'est pas ignoré par git dans le dépôt principal : ne pas y faire `git add -A`.
- `.gitignore` exclut `*.obj` et `*.view`. Suivis malgré tout (`git add -f`) : `assets/urdf/cone.obj`, qui est une source,
  et les deux `.view`. Les 39 `assets/generated/*.obj` (30 Mo) ne sont pas suivis : voir « Après un clone ».
- Pas de reflet sur le sol (0,14 dans la source), ni de frottement de roulement (5e-4) ; contact rigide et non
  compliant ; marqueurs bleus des pinces non dessinés ; frottement appliqué sur l'axe de la tige.
- La sphère quitte la table environ une image (0,08 s) plus tôt que dans le GIF : c'est l'écart le plus visible.
- Blancs du robot plus clairs de 20 à 30 niveaux ; teintes de la sphère et du cuboïde un peu différentes.
- Le message « Solid circular cross-section: r=1 » est sans effet : les rigidités de section sont données directement.
- La tige se retend un peu plus tard que dans le GIF vers l'image 71 ; les objets ne tournent pas exactement de la
  même façon pendant leur chute.
