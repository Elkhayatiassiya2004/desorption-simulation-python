# Cycle de Rankine OTEC à l'ammoniac (NH₃) — Reproduction DWSIM en Python

Application web interactive (**Streamlit**) reproduisant une simulation **DWSIM** (modèle thermodynamique **Peng-Robinson**) d'une centrale **OTEC** (*Ocean Thermal Energy Conversion*) fonctionnant avec un cycle de Rankine à l'ammoniac pur entre l'eau de surface (25 °C) et l'eau profonde (5 °C).

## Architecture du projet

- `thermo.py` — Cœur de calcul thermodynamique indépendant de Streamlit (`CoolProp` avec backend `PR` ou `HEOS`), calcul des courants, bilans énergétiques, pincements, débit minimal d'eau profonde et données de référence DWSIM.
- `pfd.py` — Génération dynamique du schéma de procédé (PFD) en SVG vectoriel.
- `app.py` — Interface web Streamlit en français (barre latérale paramétrable + 6 onglets interactifs).
- `test_thermo.py` — Tests `pytest` validant la concordance avec DWSIM, la fermeture du bilan et la gestion des erreurs.
- `requirements.txt` — Dépendances Python requises.

## Installation et lancement

Prérequis : **Python 3.10+**

1. Installer les dépendances :
   ```bash
   pip install -r requirements.txt
   ```

2. Lancer les tests de validation :
   ```bash
   pytest -v
   ```

3. Démarrer l'application web :
   ```bash
   streamlit run app.py
   ```

## Description des onglets (aperçu de l'interface)

- **Barre latérale** : sélection du modèle (`Peng-Robinson (comme DWSIM)` ou `Référence (HEOS)`), paramètres modifiables par équipement avec unités et bornes, option « Reproduire le cas DWSIM (eau profonde 50/50 NH3-H2O) », et bouton **Réinitialiser aux valeurs du professeur**.
- **Bandeau supérieur** : métriques clés (P1, puissance turbine E1, puissance nette, chaleurs échangées, débit minimal d'eau profonde pure pour le pincement cible) et alertes automatiques en cas d'anomalie (courant 2 non diphasique, violation du second principe / pincement négatif).
- **Onglet 1 — Schéma de procédé** : PFD SVG interactif affichant les équipements (`HX-2`, `R-1`, `X-1`, `HX-3`, `PUMP-1`), les courants ammoniac (`1`, `2`, `3`, `4`, `1A`) avec `T (°C)`, `P (atm)` et fraction vapeur `x`, les courants d'eau (`SURFACE WATER IN/OUT`, `DEPTH WATER IN/OUT`) et les flux d'énergie (`E1`, `E4`).
- **Onglet 2 — Résultats par étape** : fiches détaillées pour chaque équipement avec entrées, propriétés thermodynamiques des courants associés et commentaire d'analyse.
- **Onglet 3 — Tableau des courants** : tableau complet (`T` en °C et K, `P` en atm et Pa, débit en g/s et kg/s, `h`, `s`, fraction vapeur, phase) avec export **CSV**.
- **Onglet 4 — Diagramme T-s** : graphique Plotly traçant la cloche de saturation de l'ammoniac, la détente isentropique théorique `1 → 2s`, le cycle réel `1 → 2 → 3 → 4 → bulle(P1) → 1A` et les points annotés.
- **Onglet 5 — Bilans et rendement** : puissances `W_turbine`, `W_pompe`, `W_net` (en kW et kcal/h), chaleurs `Q_évap` et `Q_cond`, rendement thermique, rendement de Carnot, rapport des deux, résidu du bilan d'énergie et débit minimal d'eau profonde pure.
- **Onglet 6 — Comparaison avec DWSIM** : tableau comparatif coloré (`< 1 %` vert, `1–5 %` orange, `> 5 %` rouge) et diagramme à barres Plotly des écarts relatifs par rapport aux valeurs DWSIM de référence.

## Comparaison des résultats : DWSIM vs Python

Le tableau ci-dessous compare les valeurs exactes extraites du fichier DWSIM (`dwsim_rankine_cycle_backup.dwxmz`, package thermodynamique **Peng-Robinson**) avec les résultats obtenus par le modèle Python (`thermo.py` / `CoolProp`) en mode **Peng-Robinson (`PR`)** et en mode de référence **Helmholtz (`HEOS`)**, pour les paramètres par défaut du cas d'étude (`T1 = 20 °C`, `P2 = 613 145 Pa`, `ṁ_NH3 = 1,0 kg/s`, `η_turbine = η_pompe = 75 %`, `ṁ_surf = 180,77 kg/s`, `ṁ_prof = 35,36 kg/s`).

| Grandeur                                | Unité  | DWSIM (`PR`)     | Python (`PR`)    | Écart (`PR`) | Python (`HEOS`)  | Remarque                          |
| :-------------------------------------- | :----: | :--------------: | :--------------: | :----------: | :--------------: | :-------------------------------- |
| Pression haute `P1` (courant `1`)       |   Pa   |   854 616,87     |   854 976,94     |   0,042 %    |   857 039,77     | Quasi-identique                   |
| Pression haute `P1` (courant `1`)       |  atm   |     8,4344       |     8,4380       |   0,042 %    |     8,4583       | —                                 |
| Pression basse `P2` (courants `2`, `3`) |   Pa   |   613 148,00     |   613 144,93     |   0,001 %    |   613 144,93     | Paramètre d'entrée                |
| Température sortie turbine `T2`         | K (°C) | 283,150 (10,000) | 283,182 (10,032) |   0,011 %    | 283,072 (9,922)  | Écart calculé en K                |
| Fraction vapeur sortie turbine `x2`     |   -    |     0,98468      |     0,98457      |   0,012 %    |     0,98106      | Sortie diphasique                 |
| Température sortie condenseur `T3`      | K (°C) | 283,150 (10,000) | 283,182 (10,032) |   0,011 %    | 283,072 (9,922)  | Liquide saturé                    |
| Température sortie pompe `T4`           | K (°C) | 283,227 (10,077) | 283,271 (10,121) |   0,016 %    | 283,154 (10,004) | —                                 |
| Température sortie évap. `T1A` (`A1`)   | K (°C) | 293,150 (20,000) | 293,150 (20,000) |   0,000 %    | 293,150 (20,000) | Vapeur saturée                    |
| Température eau surface sortie          | K (°C) | 296,584 (23,434) | 296,463 (23,313) |   0,041 %    | 296,518 (23,368) | Eau pure (25 °C en entrée)        |
| Température eau profonde sortie         | K (°C) | 280,193 (7,043)  | 286,515 (13,365) |   2,256 %    | 286,237 (13,087) | Eau pure vs 50/50 NH₃-H₂O (DWSIM) |
| Puissance turbine `X-1` (`E1`)          |   kW   |     32,2096      |     32,2519      |   0,132 %    |     31,4981      | —                                 |
| Puissance pompe `PUMP-1` (`E2`/`E4`)    |   kW   |      0,5167      |      0,5766      |   11,580 %   |      0,5203      | Densité liquide `PR` (`HEOS` 0,7%)|
| Puissance nette `W_net`                 |   kW   |     31,6928      |     31,6753      |   0,055 %    |     30,9778      | `W_turbine − W_pompe`             |
| Chaleur évaporateur `HX-2` (`Q_évap`)   |   kW   |    1 275,5253    |    1 275,3978    |   0,010 %    |    1 233,2906    | —                                 |
| Chaleur condenseur (`HX-1`/`HX-3`)      |   kW   |    1 243,8326    |    1 243,7225    |   0,009 %    |    1 202,3128    | —                                 |
| Rendement thermique `η_th`              |   %    |      2,4847      |      2,4836      |   0,045 %    |      2,5118      | `W_net / Q_évap`                  |
| Rendement de Carnot `η_Carnot`          |   %    |      6,7080      |      6,7080      |   0,000 %    |      6,7080      | Sources 25 °C / 5 °C              |

> **Notes d'analyse :**
> - Sous le même modèle **Peng-Robinson (`PR`)**, l'ensemble des grandeurs principales (pression `P1`, températures du cycle, titre `x2`, puissance turbine, puissances thermiques et rendement) concordent à **moins de 0,15 %**.
> - L'écart de **11,58 %** sur la puissance de pompe (`0,5167 kW` vs `0,5766 kW`) s'explique par le volume molaire liquide calculé par l'équation d'état `PR` pure dans CoolProp (sans translation de volume) ; le modèle de référence `HEOS` donne `0,5203 kW` (à `0,70 %` de DWSIM).
> - Dans le fichier DWSIM, le courant `depth wter in` contient un mélange équimolaire `50 % NH3 / 50 % H2O` (vaporisation partielle entre `5 °C` et `7,04 °C`), alors que Python modélise de l'eau de mer pure (`13,37 °C` en sortie pour `35,36 kg/s`, nécessitant un débit minimal d'eau pure de `73,36 kg/s` pour respecter un pincement de `1 K`).
