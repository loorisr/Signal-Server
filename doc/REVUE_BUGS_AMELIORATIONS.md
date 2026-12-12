# Revue du code : bugs et améliorations

Revue du 11/12/2026, commit `06e2d44`.

Méthode : lecture de tout `src/` hors cœur ITM vectorisé (`itm_batch.cc`) et hors `tinycolormap.hpp`, compilation (`-Wall -Wextra -Wpedantic` : aucun warning), puis exécutions sur les tuiles GLO-90 locales (TX 43.40 N 6.30 E, 450 MHz). Les points marqués **vérifié** ont été confirmés par une exécution ; les autres viennent de la lecture du code.

Plusieurs corrections changent les cartes produites. Elles cassent donc l'identité bit à bit avec le code d'origine, que le README met en avant. Il faut décider si cette identité doit rester la référence ou si l'on accepte une nouvelle référence plus juste.

> **Mise à jour du 12/12/2026 : état des corrections**
>
> | # | Sujet | État |
> |---|-------|------|
> | 1 | Terrain décalé d'un pixel | ✅ corrigé |
> | 2 | Profil ITM arrêté avant le pixel / le RX | ✅ corrigé |
> | 3 | Hauteurs des modèles empiriques | ✅ corrigé |
> | 4 | `-pe`, modes Ericsson, COST231 mode 2 | ✅ corrigé (coefficients Ericsson « rural » de la littérature à revérifier) |
> | 5 | SUI `log10(f/2000)` | ✅ corrigé |
> | 6 | `-ked` | ✅ corrigé (Bullington ITU-R P.526, modèles empiriques uniquement) |
> | 20 | `Distance()` en float | ✅ corrigé (haversine en double) |
> | 7 à 19 | | ⏳ à faire |
>
> Essais sur la carte de test à 100 km (GLO-90, 43.40 N 6.30 E) :
> - la nouvelle carte exacte diffère de l'ancienne de plus de 3 dB sur environ 24 % des pixels (points 1 et 2), puis sur 3,7 % de plus avec la correction de `Distance()` ;
> - `-fast` reste à 0,02 % des pixels au-delà de 3 dB du mode exact ;
> - le résultat est identique quel que soit le nombre de threads ;
> - le temps de calcul ne change pas (0,65 à 0,73 s en exact, 0,27 s en `-fast`) ;
> - en PPA, un lien de 1,4 km donnait 0 km et 0 dB ; il donne maintenant 1,39 km, comme la référence en double.

## Résumé par priorité

| # | Sujet | Gravité | Effort |
|---|-------|---------|--------|
| 1 | Terrain décalé d'un pixel vers le sud | **Haute** : 25 % des pixels changent de plus de 3 dB | Faible |
| 2 | Profil ITM qui s'arrête un échantillon avant le pixel (2 avant le RX en PPA) | **Haute** | Moyen |
| 3 | Modèles empiriques : hauteur RX passée en altitude AMSL | **Haute** : jusqu'à environ 30 dB d'erreur | Faible |
| 4 | `-pe` non validé : Hata renvoie 0 dB ; Ericsson a ses modes inversés | **Haute** | Faible |
| 5 | SUI : terme de fréquence `log10(f/2)` au lieu de `log10(f/2000)` | **Haute** : +18 dB à 3,5 GHz | Trivial |
| 6 | `-ked` : appliqué à ITWOM et NTIA, +3 dB même en visibilité directe | Moyenne | Faible |
| 7 | Les 3 ITM (`-pm 1/8/13`) n'utilisent pas le même mode de variabilité ; NTIA en float | Moyenne | Faible |
| 8 | Antiméridien et pôles : tuiles non trouvées, allocations énormes | Moyenne | Faible |
| 9 | `GetElevation()` renvoie -5000 m hors de la grille | Moyenne | Faible |
| 10 | Codes de sortie : 0 même en cas d'échec | Moyenne (pour l'API) | Faible |
| 11 | Diagramme d'antenne : un zéro donne 0 dB (gain maximal) | Moyenne | Faible |
| 12 | PPA : angle de première obstruction faux | Moyenne | Trivial |
| 13 | Affichage du champ : les valeurs négatives en dBµV/m sont masquées même avec `-rt` | Faible | Trivial |
| 14 | Troncature float → int des niveaux (biais jusqu'à 1 dB) | Faible | Trivial |
| 15 | Précision float de la loi des cosinus | Faible | Faible |
| 16 | Division par zéro dans `ObstructionAnalysis` | Faible | Trivial |
| 17 | Robustesse de la ligne de commande | Faible | Moyen |
| 18 | Tuile présente mais illisible traitée comme de la mer | Faible | Trivial |
| 19 | Code mort, `test.sh` obsolète, logs faux | Faible | Faible |
| 20 | `Distance()` en float : 0 km sous environ 2 km, distances quantifiées au-delà | **Haute** en PPA | Trivial |

---

## Bugs

### 1. Terrain décalé d'un pixel vers le sud (vérifié) — **corrigé**

`src/inputs.cc:467`

```c++
int gx = gx_base + (ppd - 1 - r);
```

Les tuiles Copernicus sont en *pixel-is-point*, et la ligne 0 est centrée exactement sur le bord nord de la tuile :

```
gdalinfo Copernicus_DSM_COG_30_N43_00_E006_00_DEM.tif
Origin = (5.999583333333334, 44.000416666666666)   # = 44.0 + 1/2 pixel
AREA_OR_POINT=Point
```

La ligne `r` est donc à la latitude `tile_lat + 1 - r/ppd`. Le code la range à l'indice `x` correspondant à `tile_lat + 1 - (r+1)/ppd` : toute l'altimétrie est décalée d'une ligne vers le sud, soit environ 93 m en GLO-90 et 31 m en GLO-30. Les longitudes sont correctes.

Vérification au point 43.5 N 6.5 E : `gdallocationinfo -geoloc` renvoie 167.02 m (ligne 600), alors que le code lit la ligne 599 (169.05 m).

Impact mesuré en corrigeant (copie de travail, `-R 100`, ITM exact, comparaison des `SS_RAW_DUMP`) :

| écart | > 1 dB | > 3 dB | > 6 dB | > 10 dB | > 20 dB |
|---|---|---|---|---|---|
| pixels | 45 % | 25 % | 14 % | 7,7 % | 2,4 % |

L'écart moyen est de 3,3 dB, le 99e centile de 30 dB. Ce décalage explique probablement une partie de l'écart avec itm-api décrit dans le README (14 m d'écart moyen d'altitude).

**Correction**

- `gx = gx_base + ppd - r` ;
- allouer une ligne de plus (`dem_height_px = tiles_lat * ppd + 1` dans `alloc_dem`, `src/geo.cc:622`). La ligne nord de la tuile la plus au nord tombe alors à `x = tiles_lat * ppd`. La ligne `x = 0` ne sera jamais lue grâce à la marge d'un pixel de `LoadTopoData` ;
- revoir le commentaire de `LoadTopoData` (`src/inputs.cc:513-516`) et le paragraphe du README sur le bord de tuile. Une fois corrigé, c'est le bord **sud** de chaque tuile qui lit la tuile voisine, et non le bord nord.

Au-delà de 50° de latitude, les tuiles ont moins de colonnes (800 au lieu de 1200 entre 50 et 60°). `GDALRasterIO` les rééchantillonne en mode *area*, ce qui laisse un décalage résiduel d'environ 1/4 de pixel en longitude. Pour l'éviter, utiliser `GDALRasterIOEx` avec une fenêtre source décalée d'un demi-pixel.

### 2. Profil ITM qui s'arrête un échantillon avant le pixel calculé — **corrigé**

`src/models/los.cc:609` (et `:500` pour `-fast`), `src/outputs.cc:516-587`

```c++
elev[0] = y - 1;   /* profil = path.elevation[0 .. y-1] */
...
PutSignalXY(px, py, ...);   /* px, py = pixel de l'échantillon y */
```

Avec `elev[x+2] = path.elevation[x]` et `elev[0] = y-1`, le profil a `y` points, de l'échantillon 0 à `y-1`. Le résultat est pourtant écrit dans le pixel de l'échantillon `y`. Le RX du calcul ITM est donc un pas plus près du TX (65 à 93 m en GLO-90), avec l'altitude du pixel précédent. Le README dit l'inverse : « the profile from the TX to the ray sample that falls in that pixel ». Cette erreur vient de SPLAT.

En mode PPA, c'est pire. La boucle s'arrête à `y = path.length - 2` et la perte reportée correspond au profil qui s'arrête à l'échantillon `path.length - 3`. Le RX réel est l'échantillon `path.length - 1`. Le « Computed path loss » est donc calculé **1 à 2 pas avant le RX**, alors que le rapport affiche l'altitude du vrai RX.

**Correction**

- Carte : `elev[0] = y`, et ajuster `ray_ctx` / `ITM_batch`, dont les commentaires parlent du préfixe `elev[2..y+1]`.
- PPA : construire un profil uniforme qui se termine exactement sur le RX. Par exemple `n = ceil(path_length)` pas de `total / n` dans `ReadPath`, puis calculer à `y = path.length - 1`. Il faut aussi trancher la question du clutter au point RX : il n'y en a pas aux extrémités, mais il y en a sur les points intermédiaires utilisés comme RX en mode carte.

### 3. Modèles empiriques : hauteur du récepteur en altitude AMSL (vérifié) — **corrigé**

`src/models/los.cc:667-669`, `src/outputs.cc:584-586`

```c++
loss = computeLoss(prop_model, source.alt, destination.alt,
                   path.elevation[y] + destination.alt, ...);
                   //  ^ rx_terrain_alt = sol AMSL + hauteur RX
```

Hata, COST231, ECC33, SUI, Ericsson, Egli et Plane Earth reçoivent `rx_terrain_alt`, c'est-à-dire l'altitude du sol plus la hauteur du RX, comme **hauteur d'antenne mobile**. Ces modèles sont prévus pour 1 à 10 m. À l'inverse, le TX reçoit sa hauteur au-dessus du sol (`source.alt`), sans son altitude.

Exemple vérifié : Hata urbain à 450 MHz, RX à 1,5 m sur un sol à 200,8 m. On obtient `C_H(hM = 202 m) = 31,5 dB` au lieu de `C_H(1,5 m) ≈ 0 dB` : la perte est **sous-estimée d'environ 32 dB** (120,5 dB calculés, environ 152 dB attendus). Plus le terrain est haut, plus le signal est fort, quel que soit le relief entre TX et RX. Pour COST231 en mode 3, la correction `(1.1 log f − 0.7)·hM` dépasse 500 dB avec `hM = 200`.

`ecc33.cc:9-11` contient un bricolage (`RxH = RxH/(d*2)`) qui ne sert qu'à compenser ce problème.

**Correction** : `hM` = hauteur du RX au-dessus du sol. `hB` = hauteur effective du TX : `(sol TX + hauteur TX) − sol RX`, ou mieux, par rapport au sol moyen entre 3 et 15 km comme dans la définition Hata / ITU-R P.529, bornée à la plage du modèle. Supprimer ensuite le bricolage d'ECC33.

### 4. `-pe` non validé, modes Ericsson inversés (vérifié) — **corrigé**

- `src/cmdline.cc:436-442` : aucune validation de `-pe`. `HATApathLoss` renvoie `0` si le mode n'est pas 1, 2 ou 3 (`src/models/hata.cc:57`). Avec `-pe 4`, le PPA affiche « Computed path loss: 0.00 dB » et sur une carte chaque pixel reçoit la pleine puissance. **Vérifié.**
- `src/models/ericsson.cc:19-26` : le code associe `mode == 1` à « Rural », alors que l'aide indique `1=Urban, 3=Rural`. Sur le même lien, on obtient 169,3 dB avec `-pe 1` et 95,4 dB avec `-pe 3`. **Vérifié.** Les coefficients « rural » de la littérature (a1 = 100,6) donnent d'ailleurs une perte bien plus forte qu'en urbain : il faut revérifier la source.
- `src/models/cost.cc:47-51` : le mode 2 de COST231 (1500 à 2000 MHz) utilise `8.29·(log 1.54·hM)² − 1.1`, qui est la correction « grande ville, f ≤ 200 MHz ». Il faudrait `(1.1 log f − 0.7)·hM − (1.56 log f − 0.8)`. Le `C = −3` du mode 3 n'est pas standard.

**Correction** : valider `-pe ∈ {1,2,3}` dans `parse_cmdline`, aligner Ericsson sur l'aide et corriger COST231 en mode 2.

### 5. SUI : terme de correction en fréquence (vérifié) — **corrigé**

`src/models/sui.cc:61`

```c++
Xf = 6.0 * log10(f / 2.0);      // f en MHz → devrait être f / 2000
```

À 3,5 GHz, on obtient `Xf = 19,4 dB` au lieu de 1,46 dB, soit **+18 dB**. `Xh` utilise en plus la hauteur RX AMSL (point 3). Le modèle n'est valable qu'au-dessus de 1900 MHz, mais la validation n'impose que 150 MHz.

### 6. `-ked` (diffraction en lame de couteau) — **corrigé**

`src/models/los.cc:672`, `src/models/los.cc:235-270`

- La condition `knifeedge && prop_model > 1` inclut ITWOM (8) et NTIA ITM (13), qui calculent déjà la diffraction. L'aide dit « Already on for ITM », mais la règle ne couvre que `-pm 1`.
- `ked()` renvoie `rxobaoi / (300/freq) + 3`. Quand `rxobaoi == 0` (visibilité directe), elle renvoie donc **+3 dB**, sur tous les pixels dégagés. Les unités n'ont pas de sens (des degrés divisés par une longueur d'onde), `obh` part de 0 au lieu de l'altitude du TX, et la courbure de la Terre est ignorée.

**Correction** : limiter `-ked` aux modèles empiriques et le remplacer par une méthode documentée (Deygout ou Bullington, ITU-R P.526), ou bien le retirer.

**Fait (12/12/2026)** :
- `ked()` applique maintenant la méthode de Bullington de l'ITU-R P.526-15 §4.5.1 : une arête équivalente, Terre à 4/3, J(ν) et correction de longueur ;
- elle porte sur le même profil que le modèle, y compris en PPA, où `-ked` était auparavant ignoré ;
- elle ne s'applique qu'aux modèles empiriques et à FSPL : avec `-pm 1, 2, 8, 13`, `-ked` est ignoré avec un avertissement.

Essais (450 MHz, TX à 30 m, RX à 1,5 m) :

| Lien | FSPL + `-ked` | ITM |
|---|---|---|
| Dégagé | 0 dB ajouté | identique à FSPL |
| Obstrué | 141 dB | 146 dB |
| Obstrué | 146 dB | 144 dB |
| Obstrué | 160 dB | 181 dB |

Coût sur une carte à 100 km avec `-pm 7` : 0,9 s au lieu de 0,18 s (un parcours du profil par pixel).

### 7. Les trois implémentations ITM ne sont pas comparables

- `-pm 1` : `mdvar = 12` (`src/models/itwom3.0.cc:3030`, `:3064`), mode mobile sans variabilité de lieu ;
- `-pm 8` (ITWOM) : `mode_var = 1` (`src/models/itwom3.0.cc:3306`), mode « accidental » ;
- `-pm 13` (NTIA) : `MDVAR__SINGLE_MESSAGE_MODE` (`src/models/los.cc:349`). Dans ce mode, `z_T = z_S` (`src/models/NTIA/Variability.cpp:137`) : **`-rel` est ignoré**.

À 50 %/50 % les écarts restent faibles, mais avec `-rel 90` les trois modèles divergent. De plus, le code NTIA a été converti en float (commit `0b506dc`) et il est compilé avec `-ffast-math`. Ce n'est donc plus l'implémentation de référence, alors que le README compare `-pm 13` à itm-api en parlant de « same ITM version ».

**Correction** : passer à NTIA un `mdvar` cohérent avec `-pm 1` (`MOBILE_MODE + 10`), ou documenter la différence. Remettre `models/NTIA/*` en double, sans fast-math (`set_source_files_properties(... COMPILE_OPTIONS "-fno-fast-math")`). Ce n'est pas le chemin critique en performance.

### 8. Antiméridien, pôles et rayon non borné

- `src/inputs.cc:416-424` : le nom de tuile est construit avec `tile_lon` tel quel. Près de ±180°, on cherche `E180` ou `W181`, qui n'existent pas : la zone est traitée comme de la mer, sans erreur. `ReadPath` (`src/geo.cc:285`) ne gère pas non plus le passage de longitude. Le TODO de `LoadTopoData` (`:510`) et celui de `main.cc:146` le reconnaissent. **Correction** : normaliser la longitude uniquement pour le nom de fichier et garder l'index de grille non replié.
- Il n'y a pas de borne sur `-R` ni sur `|lat|` (l'aide dit ±70, la validation accepte ±90). `-R 1000` à 1200 ppd représente environ 20 × 27 tuiles, soit environ 9 Go pour `dem_data`, `dem_signal` et `owner_map`. À 89,9° de latitude, `p_rad` devient presque nul et la largeur en longitude explose. **Correction** : valider `|lat| ≤ 85` (ou borner la largeur en longitude à 360°), plafonner `-R`, et estimer la mémoire avant d'allouer.

### 9. `GetElevation()` renvoie -5000 m hors de la grille

`src/geo.cc:233`. En PPA, la zone chargée est la boîte englobante des deux extrémités (`src/main.cc:146-151`). Le grand cercle s'en écarte vers le pôle : sur un lien est-ouest de 300 km à 60° N, le milieu est environ 3,5 km plus au nord. Si ce renflement franchit un bord de tuile, le profil contient des points à **-5000 m** et le résultat ITM n'a plus de sens. **Correction** : calculer la boîte à partir du chemin échantillonné (ou ajouter une marge suffisante), et renvoyer 0 en signalant le cas au lieu de -5000.

### 10. Codes de sortie

`main()` renvoie 0 dans plusieurs cas d'échec :

- l'écriture GeoTIFF échoue (`src/outputs.cc:87-92`, simple log) ;
- `PathReport` détecte « Model error! » (`src/outputs.cc:630-635`) ;
- aucune tuile DEM n'est trouvée (simple avertissement).

Pour un appel depuis splat-API, il faut un code non nul, au moins pour les deux premiers cas, et une option pour rendre le troisième fatal.

### 11. Diagramme d'antenne : un zéro vaut le gain maximal

`src/inputs.cc:322` : `linear == 0 → 0 dB`, un comportement hérité de SPLAT. Un vrai zéro du diagramme (amplitude 0,0) produit donc le **gain maximal** au lieu d'un creux. De plus, l'interpolation de l'azimut (`:117-140`) ne passe pas par 360/0 : si le fichier commence à 10° et s'arrête à 350°, les secteurs 0–10° et 350–360° restent à 0, donc à 0 dB. **Correction** : plancher à -60 dB par exemple, et interpolation circulaire.

Dans le rapport PPA (`src/outputs.cc:494-497`), l'étiquette « Rx antenna pattern towards Tx » désigne en réalité le diagramme du TX vers le RX. La même valeur en dB est affichée deux fois, alors que la première était censée être linéaire.

### 12. PPA : angle de première obstruction faux

`src/outputs.cc:538` :

```c++
distance = path.distance[y] - path.distance[x];   // distance depuis le RX
```

L'angle est calculé depuis le TX, il faut donc `path.distance[x]`, comme dans `PlotPropPath` (`src/models/los.cc:575`). Le clutter est aussi absent ici, alors qu'il est présent dans la carte. Seuls les calculs avec un fichier `.el` sont concernés.

### 13. Champ (dBµV/m) : les valeurs négatives sont toujours masquées

`src/outputs.cc:201` : la condition `sig < 0 || ...` masque les champs négatifs, qui sont des valeurs valides, même avec `-rt -10`. Remplacer par `sig <= SIGNAL_NODATA`.

### 14. Troncature des niveaux

`src/models/los.cc:693-703` : `PutSignalXY(px, py, dBm)` convertit un float en int par troncature vers zéro : -95,7 donne -95 et 95,7 donne 95. Le biais va jusqu'à 1 dB, dans un sens différent selon le signe. Utiliser `lrintf()`, ou stocker au dixième de dB (voir l'amélioration A).

### 15. Précision float de la loi des cosinus

`ElevationAngle` (`src/geo.cc:250-258`), `ElevationAngle2`, `PlotPropPath` (`src/models/los.cc:562-584`), `PathReport` et `ObstructionAnalysis` calculent `(a² + d² − b²)/(2ad)` avec `a, b ≈ 6,4e6` à `8,5e6` m en float. Ces carrés valent environ 4 à 7e13 et leur ulp est de 4 à 8e6 m². L'erreur d'angle équivaut à environ 0,3 m / d, soit environ 0,2° à 100 m et 0,03° à 1 km. Elle se voit sur la lecture du diagramme d'élévation près du TX. `PlotLOSPath` utilise déjà la forme factorisée `(h1−h2)(2R+h1+h2) + d²` : la reprendre partout, ou passer en double.

### 16. Division par zéro dans `ObstructionAnalysis`

`src/geo.cc:449-457` : la boucle commence à `x = path.length - 1`, c'est-à-dire au RX lui-même, où `d_x = 0`. On obtient ±inf ou NaN. Si `clutter ≥ hauteur RX`, une obstruction est signalée *au RX*. Sous `-ffast-math`, les inf/NaN sont en plus un comportement indéfini. Commencer la boucle à `path.length - 2`.

### 17. Ligne de commande

- `int ter;` (`src/cmdline.cc:353`) et `int temp;` (`:430`) ne sont pas initialisés si `sscanf` échoue (`-te abc`, `-pm x`) : comportement indéfini.
- `-lat` et `-lon` utilisent `atof` sans contrôle : `-lat abc` donne 0, une latitude valide.
- `-rlo` sans `-rla` est ignoré sans message, car seul `-rla` active le mode PPA (`:282-296`).
- `-rt` est lu en `%d`, donc `-rt -95.5` devient -95. `-number_threads` n'a pas de borne haute. `-rot 359.5` devient 0 au lieu d'être pris modulo 360.

**Correction** : `strtod`/`strtol` avec contrôle de `endptr`, ou `getopt_long` / CLI11, et une validation par option.

### 18. Tuile illisible traitée comme de la mer

`src/inputs.cc:432-437` : tout échec de `GDALOpen` renvoie `-ENOENT`, donc « mer », avec un simple log de debug. Une tuile corrompue ou sans droits de lecture donne un terrain plat sans avertissement. **Correction** : `stat()` d'abord ; si le fichier existe mais ne s'ouvre pas, renvoyer une erreur.

### 19. Code mort, tests et logs

- `PlotPath()` (`src/models/los.cc:797-845`) fait son calcul puis jette le résultat. Elle est appelée en PPA (`src/main.cc:103`) pour rien.
- `GetSignal`, `LonDiff`, `hzns_inprogress`, `d1thx_no_interpolation`, `calculate_delta_h_fast` et `z1sq1_and_detrend` ne sont jamais appelées. `cnt_PlotPropagation` n'est jamais incrémenté.
- La branche gnuplot de `PathReport` (`graph_it`, `system("gnuplot ppa.gp")`, qui écrit `ppa.gp` dans le répertoire courant) n'est jamais exécutée.
- `test.sh` est entièrement obsolète : il utilise `signalserverLIDAR`, `-sdf`, `-udt`, `-m` et des sorties `.ppm`.
- Logs faux :
  - `src/models/los.cc:722` affiche le rayon en mètres suivi de « km » (vu : « radius of 100000.00 km ») ;
  - `:734` affiche `{}W` pour une longitude positive vers l'est ;
  - le rapport PPA appelle « Downtilt angle » un angle d'élévation ;
  - l'aide de `-ant` et la plage de latitude diffèrent du README.

### 20. `Distance()` perd toute précision sur les courtes distances — **corrigé**

`src/geo.cc:21-32` calcule `acos(sin·sin + cos·cos·cos Δλ)` en float. Pour un angle θ, le produit scalaire vaut 1 − θ²/2. En float, l'écart à 1 est inférieur à la précision dès que θ²/2 < 6e-8, soit environ 2 km. Exemple vérifié : TX 43.0001 N 6.30 E, RX 42.99 N 6.31 E (1,4 km). Le rapport PPA affiche « Distance to Rx: 0.00 kilometers », une perte de 0 dB et +42 dBm reçus. Le code d'origine fait la même chose.

Au-delà, la distance reste quantifiée : environ 2,5 % d'erreur à 10 km et environ 25 m à 100 km. Comme `ReadPath` en tire le pas du profil, les rayons des cartes sont aussi touchés.

**Correction** : formule de haversine (stable pour les petits angles), calculée en double.

---

## Améliorations

### A. Sortie GeoTIFF « données »

Aujourd'hui, seul un RGBA 8 bits est produit. Un GeoTIFF à une bande (Int16 au dixième de dB, ou Float32), avec la valeur NoData = `SIGNAL_NODATA`, permettrait à l'API de :

- changer de palette et de seuil sans relancer le calcul ;
- interroger la valeur en un point ;
- calculer des recouvrements entre émetteurs.

`SS_RAW_DUMP` fait déjà presque tout le travail. On pourrait aussi faire de `-geotiff` l'option par défaut, puisque c'est la seule sortie restante. Aujourd'hui, l'oublier fait tourner tout le calcul pour rien.

### B. Mémoire

Mesuré : 281 Mo de RSS pour `-R 100` à 1200 ppd ; en HD (3600 ppd), il faut compter environ 9 fois plus, soit environ 2,5 Go.

- Limiter la grille à la boîte englobante (plus la marge) au lieu de tuiles entières d'un degré. Un rayon de 100 km couvre environ 1,8° × 2,5° mais charge 3 × 4 tuiles, soit 2 à 3 fois moins de mémoire et d'initialisation.
- Une allocation contiguë avec un tableau de pointeurs de lignes, au lieu d'un `new` par ligne (`src/geo.cc:625-633`, 10 800 allocations en HD).
- Lire GDAL directement dans `dem_data` (avec un `nLineSpace` négatif) au lieu d'un tampon temporaire de `ppd²` floats par tuile (52 Mo en HD), et limiter le nombre de threads de chargement. Aujourd'hui, il y a un `std::async` par tuile, sans limite.

### C. Tests et intégration continue

- Remplacer `test.sh` par un test de non-régression : petite tuile DEM découpée commitée, `SS_RAW_DUMP` comparé à une référence avec une tolérance, et seuils par mode (exact, `-fast`).
- Ajouter des tests unitaires des modèles empiriques contre des valeurs publiées. Ils auraient détecté les points 3, 4 et 5.
- Une GitHub Action pour compiler et lancer ces tests (il n'y a pas de `.github/`).

### D. Avertissements de domaine de validité

Avertir quand on sort de la plage d'un modèle :

| Modèle | Fréquence (MHz) | Hauteur TX (m) | Distance (km) |
|---|---|---|---|
| Hata | 150–1500 | 30–200 | 1–20 |
| COST231 | 1500–2000 | | |
| ECC33 | 700–3500 | | |
| SUI | 1900–11000 | | |
| Egli | 30–1000 | | |

Aujourd'hui, seule la condition `f < 150` est contrôlée, et seulement pour `-pm 3` à `-pm 6`.

### E. Portée de `-ffast-math`

Le limiter aux fichiers critiques en performance (`itwom3.0.cc`, `itm_batch.cc`, `los.cc`). Garder `geo.cc`, `outputs.cc`, `inputs.cc` et le code NTIA en arithmétique stricte : du code y dépend des inf (point 16), et la boucle `volatile` de `PlotPropagationRadius` sert justement à contourner fast-math.

### F. Cache DEM

La clé du cache (`src/inputs.cc:354-357`) ne contient pas le répertoire DEM. Deux jeux de tuiles portant les mêmes noms se partagent le cache, et seule la date de modification les distingue. Ajouter un hachage du chemin, ou la taille de la source, dans l'en-tête.

### Vérifié, pas un problème

La recherche de la première obstruction pour le diagramme d'élévation est en O(n²) par rayon. Mesure à `-R 100` : 0,75 s sans antenne et 0,73 s avec `dipole`. La boucle sort tôt, donc ce n'est pas un problème en pratique.
