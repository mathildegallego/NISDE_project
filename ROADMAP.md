# Roadmap — Projet NISDE (MATH-450)

**Article :** A. Neuenkirch & L. Szpruch, *First order strong approximations of scalar SDEs defined in a domain*, Numer. Math. (2014)
**Équipe :** Membre A = `<prénom>` · Membre B = `<prénom>`
**Rendu rapport + code :** lundi **4 janvier 2027** (inclus) — objectif interne : **dimanche 3 janvier**
**Oral :** individuel, 30 min (12 min de présentation + questions sur le projet **et sur tout le cours**) — date : `<à compléter>`

---

## 0. Ce que les règles imposent (checklist de conformité)

- [ ] Rapport **≤ 6 pages** (hors références et images), police **≥ 11pt**, LaTeX recommandé
- [ ] Le rapport : résumé des idées et résultats principaux · description de **nos** expériences numériques · **liens et comparaisons avec le cours**
- [ ] **Extrait de code** en annexe du PDF (hors limite de pages)
- [ ] **Archive** (.zip/.tar/.rar) avec tous les `.py` / `.ipynb` utilisés → **Python obligatoire** (le code du cours est en Matlab : on ne peut pas le rendre tel quel)
- [ ] **Déclaration d'usage d'IA** (rapport, slides, code) — inclut la conversion PDF → Markdown faite avec Marker/Claude
- [ ] Dépôt sur Moodle (vérifier si un seul dépôt par équipe ou un par membre)
- [ ] Oral : démontrer (1) compréhension complète de l'article, (2) reproduction des expériences, (3) discussion critique en lien avec le cours
- [ ] **Chacun** doit maîtriser **tout** l'article, même les parties traitées par l'autre

---

## 1. L'article en bref

**Idée :** pour une EDS scalaire `dy = a(y)dt + b(y)dw` vivant dans un domaine `D=(l,r)` avec coefficients non-Lipschitz :
1. **Transformation de Lamperti** `x = F(y)`, `F(y) = λ∫ 1/b` → EDS à **bruit additif** `dx = f(x)dt + λ dw` (Itô)
2. **Backward Euler–Maruyama (BEM)** sur `x` (drift-implicite) → bien défini grâce au drift **one-sided Lipschitz** (Lemme 2.3)
3. Retour `Y_k = F⁻¹(X_k)` → schéma **LBE** (Lamperti-Backward Euler), qui **préserve le domaine** et a un **ordre fort 1**

| Section | Contenu | Points clés |
|---|---|---|
| 1 | Intro, motivation CIR | EM classique ne préserve pas la positivité ; diffusion √y non Lipschitz ; motivation **MLMC** (Giles) |
| 2.1–2.2 | Cadre, BEM, existence (Lemme 2.3), Gronwall discret (2.4), moments (2.5) | Feller test, one-sided Lipschitz, coercivité de `G(x)=x−f(x)Δt` |
| 2.3 | **Théorème 2.7** : ordre fort 1 en `L^p`, max sur la grille | Itô sur `f(x(t))`, reste `R = R⁽¹⁾+R⁽²⁾`, BDG, Gronwall |
| 2.4 | Moments inverses de BEM (Lemmes 2.10, 2.13) | nécessaire pour Heston-3/2 et Aït-Sahalia |
| 3.1–3.2 | **CIR** + **expérience numérique** (Fig. 1) | `F(y)=√y`, BEM explicite (racine d'un trinôme) |
| 3.3–3.6 | Heston-3/2, CEV, Wright–Fisher, Aït-Sahalia | chaque fois : `F`, `f`, vérification des hypothèses, plage de `p` |
| 4 | Lien LBE ↔ **Milstein drift-implicite** pour CIR | les deux coïncident à `O(Δt²)` près ; Prop. 4.2–4.3 |
| 5 | Conclusion, questions ouvertes | tamed Euler, généralisation du lien Milstein |

> ⚠️ La conversion Markdown du paper (`docs/Neuenkirch_Szpruch_2014.md`) est abîmée dans les preuves (sections 2.2–2.4, 3.4, 4). **Travailler les preuves sur le PDF** (`docs/Neuenkirch_Szpruch_2014.pdf`).

---

## 2. Répartition du travail

Principe : chacun est **référent** d'un bloc (il l'approfondit, l'implémente, le rédige et l'explique à l'autre), mais les deux doivent pouvoir présenter l'ensemble à l'oral.

### Membre A — « Cadre théorique + CIR »
- Théorie : §1, §2.1–2.3 (Lemme 2.3, Lemme 2.5, **preuve du Théorème 2.7** en détail), §3.1–3.2, **§4 (Milstein)**
- Code : modèle CIR, LBE (formule fermée), solution de référence, étude de convergence forte (reproduction Fig. 1), Milstein drift-implicite
- Rapport : sections Méthode + Théorème + CIR

### Membre B — « Exemples + comparaisons avec le cours »
- Théorie : §2.4 (moments inverses), §3.3–3.6 (Heston-3/2, CEV, Wright–Fisher, Aït-Sahalia), motivation MLMC
- Code : schémas de comparaison (EM explicite tronqué/réfléchi, BEM sur l'EDS d'origine, tamed Euler), CEV (Newton), Wright–Fisher, petite démo MLMC
- Rapport : sections Exemples + Liens avec le cours + Discussion critique

### En commun
- Infrastructure de code (`schemes.py`, `models.py`, utilitaires de convergence), relecture croisée, figures harmonisées
- Sessions d'« enseignement croisé » : chacun explique son bloc à l'autre au tableau (voir planning)

---

## 3. Expériences numériques

| # | Expérience | Responsable | Priorité |
|---|---|---|---|
| E1 | **Reproduction Fig. 1** : CIR, κ=2, θ=0.125, σ=0.5, y₀ à fixer, T=1 ; référence BEM Δt=2⁻¹⁵ ; Δt ∈ {2⁻¹¹,…,2⁻⁸} ; M=10³ ; erreur `E|x(T)−X_N|²` en log-log ; pente attendue ≈ 2 (≙ ordre fort 1) — papier : 1.9332 | A | **Obligatoire** |
| E2 | E1 + **erreur max sur la grille** et erreur sur `y = x²` (ce que le théorème énonce vraiment) ; augmenter M et donner des **intervalles de confiance** | A | Haute |
| E3 | **Comparaison de schémas sur CIR** : EM tronqué/réfléchi (ordre ½, perte de positivité), BEM sur `y` directement, Milstein drift-implicite (§4), LBE — ordre empirique + % de trajectoires invalides | B (+A pour Milstein) | Haute |
| E4 | **Sensibilité au ratio de Feller** `ν = 2κθ/σ²` : ν ∈ {0.5, 1, 2, 4, 8} → quand l'ordre 1 se dégrade-t-il ? À confronter à la condition `p < 4κθ/(3σ²)` | A + B | Haute |
| E5 | Un **autre exemple** de l'article : CEV (BEM avec Newton) ou Wright–Fisher (domaine (0,1)) | B | Moyenne |
| E6 | **Test faible** : `E[y(T)] = θ + (y₀−θ)e^{−κT}` (exact pour CIR) → erreur faible des schémas | B | Moyenne |
| E7 | **MLMC** sur CIR : décroissance de `Var(P_ℓ − P_{ℓ−1})` (β≈2 pour LBE vs β≈1 pour EM) → coût pour une précision ε | B | Bonus |

Bonnes pratiques : graine fixée, mêmes incréments browniens pour la référence et les pas grossiers (agrégation des `Δw`), figures générées par script, paramètres dans un seul fichier de config.

### Structure de code proposée
```
NISDE_project/
├── ROADMAP.md
├── docs/         project_rules.{pdf,md} · Neuenkirch_Szpruch_2014.{pdf,md}
├── src/          models.py · schemes.py · convergence.py · mlmc.py
├── experiments/  e1_cir_reproduction.py · e3_scheme_comparison.py · …
├── figures/      (générées, pas éditées à la main)
├── report/       main.tex · refs.bib
└── slides/       slides_A/ · slides_B/
```

---

## 4. Liens avec le cours (à exploiter dans le rapport ET à l'oral)

| Cours | Lien avec l'article |
|---|---|
| L03–L04 Intégrale stochastique, **formule d'Itô** | La transformation de Lamperti est une application directe d'Itô ; calcul de `f` |
| L05 **EDS** (existence/unicité) | Hypothèses Lipschitz du cours violées ; ici existence via d'autres arguments + **test de Feller** pour rester dans D |
| L06 Feynman–Kac | (Optionnel) prix d'obligation zéro-coupon sous CIR = solution d'EDP → test faible |
| L07 **Euler–Maruyama** | EM ne préserve pas la positivité et n'est pas bien défini pour √y |
| L08 **Convergence forte** | Résultat du cours : ordre ½ en général, **ordre 1 pour bruit additif** → c'est exactement pourquoi Lamperti + Euler donne l'ordre 1 |
| L09 **Milstein** / ordre élevé | §4 : LBE ≈ Milstein drift-implicite ; ordre 1 sans terme de Lévy (scalaire) |
| L10 **Coefficients non-Lipschitz** | One-sided Lipschitz, schémas implicites vs **tamed Euler** (question ouverte du §5) |
| L11 **Stabilité asymptotique** | Drift implicite : pas de restriction de pas si K ≤ 0 (CIR : K = −κ/2) ; A-stabilité |
| L12–L13 **Convergence faible** | Strong vs weak ; le MLMC exige une bonne convergence **forte** |
| L14 | `<à vérifier en relisant la lecture>` |
| Séries | Réutiliser les idées des codes Matlab (séries 7, 8, 10, 11 : études de convergence, couplage de trajectoires) → à porter en Python |

Side notes:
Technical similarities
- Burkholder-Davis-Gundi inequality in proofs of theorem 2.7 and lemma 2.13
- Lamperti transformation to get a constant diffusion coefficient is similar to what was done in Ornstein-Uhlenbeck and Geometric Brownian Motion examples of L05. Also similar to L09 exercise session, that also have definition in a domaine. 

### Discussion critique (points forts pour l'oral)
1. **L'expérience du paper est hors du cadre de son théorème** : avec κ=2, θ=0.125, σ=0.5 → `4κθ/(3σ²) = 4/3 < 2`, donc la Prop. 3.1 (qui demande `2 ≤ p < 4κθ/(3σ²)`) ne s'applique pas. L'ordre 1 observé suggère que les hypothèses sont trop fortes (les auteurs le reconnaissent).
2. **Ce qui est mesuré ≠ ce qui est prouvé** : erreur quadratique en T seulement vs erreur `max_k` en `L^p` ; erreur sur `x` vs sur `y`.
3. **Référence = BEM fin**, pas la solution exacte → l'erreur mesurée est une erreur d'auto-convergence.
4. **M = 1000** seulement, pas d'intervalle de confiance, 4 pas de temps → incertitude sur la pente.
5. Coût : implicite mais **formule fermée** pour CIR ; Newton nécessaire pour CEV.
6. Limites : scalaire uniquement (Lamperti n'existe pas en général en dimension > 1), `b > 0` sur D requis.

---

## 5. Planning détaillé

### Semaine 1 — ven. 4 → dim. 13 décembre : compréhension + mise en place
| Date | Membre A | Membre B | Ensemble |
|---|---|---|---|
| ven. 4 – dim. 6 | Lecture complète du paper (PDF) | Lecture complète du paper (PDF) | **Réunion de lancement** (dim. 6) : valider cette roadmap, répartition, structure de code |
| lun. 7 – mer. 9 | Preuves Lemme 2.3 + Théorème 2.7 ligne par ligne | §2.4 + §3.3–3.6 : `F`, `f`, hypothèses pour chaque exemple | Mise en place du dépôt Python (`src/`, env, graine) |
| jeu. 10 – sam. 12 | Implémenter CIR + LBE + référence → **E1 v0** | Implémenter EM tronqué, BEM sur `y`, tamed Euler | — |
| **dim. 13** | | | ✅ **Jalon 1** : E1 reproduit (pente ≈ 2) ; fiches de lecture de chaque bloc |

### Semaine 2 — lun. 14 → dim. 20 décembre : expériences + enseignement croisé
| Date | Membre A | Membre B | Ensemble |
|---|---|---|---|
| lun. 14 – mer. 16 | E2 (erreur max, erreur sur y, IC) ; Milstein drift-implicite (§4) | E3 comparaison de schémas ; E6 test faible | **Session croisée 1** (mar. 15) : A explique Thm 2.7 à B |
| jeu. 17 – sam. 19 | E4 sensibilité Feller (avec B) | E5 (CEV ou Wright–Fisher) ; E7 MLMC si temps | **Session croisée 2** (ven. 18) : B explique exemples + §2.4 à A |
| **dim. 20** | | | ✅ **Jalon 2** : toutes les figures v1 ; plan du rapport figé ; liste des messages clés |

### Semaine 3 — lun. 21 → dim. 27 décembre : rédaction (rythme réduit, fêtes)
| Date | Membre A | Membre B |
|---|---|---|
| lun. 21 – mer. 23 | Rédiger Intro + Méthode + Théorème (≈ 2 p.) | Rédiger Exemples + Liens avec le cours (≈ 1,5 p.) |
| jeu. 24 – sam. 26 | 🎄 pause / tampon | 🎄 pause / tampon |
| **dim. 27** | ✅ **Jalon 3** : premier brouillon complet (même trop long) | |

### Semaine 4 — lun. 28 décembre → dim. 3 janvier : finalisation + rendu
| Date | Tâche | Qui |
|---|---|---|
| lun. 28 – mar. 29 | Rédiger Expériences + Discussion critique + Conclusion ; relecture croisée (chacun relit la partie de l'autre) | A + B |
| mer. 30 | Couper à **6 pages**, vérifier 11pt, figures finales, références | A + B |
| jeu. 31 | Nettoyage du code, README, extrait de code en annexe, déclaration IA | A (annexe) · B (archive) |
| ven. 1ᵉʳ | 🎉 tampon | — |
| sam. 2 | **Gel** : relecture finale complète, génération des figures depuis zéro (vérifier que tout tourne) | A + B |
| **dim. 3** | ✅ **Dépôt Moodle** (PDF + archive) — 1 jour de marge | A + B |
| lun. 4 | Deadline officielle (ne pas compter dessus) | — |

### Après le rendu — 5 janvier → oral : présentation individuelle
| Période | Tâche |
|---|---|
| J−21 → J−14 | Chacun prépare **ses propres slides** (12 min ≈ 10–12 slides) ; figures communes partagées. Structure : problème → Lamperti + BEM → théorème (idée de preuve) → exemples → reproduction → au-delà du papier → critique |
| J−14 → J−7 | **Révision de tout le cours** (L01–L14 + séries) : les questions peuvent porter sur n'importe quel sujet |
| J−10, J−5, J−2 | **Oraux blancs croisés** : chacun présente (chrono 12 min), l'autre pose des questions sur le projet **et** le cours pendant ~15 min |
| J−1 | Repos, relecture rapide des slides |

> Comme les oraux sont individuels, les deux présentations peuvent différer : chacun peut mettre en avant sa partie, mais **doit pouvoir répondre sur tout l'article**.

---

## 6. Questions probables à l'oral (à préparer à deux)

- Pourquoi Lamperti transforme-t-il un problème « ordre ½ » en problème « ordre 1 » ? (lien L08 : bruit additif ⇒ Euler = Milstein)
- Pourquoi un schéma **implicite** ? Que se passe-t-il avec EM explicite sur l'EDS transformée (terme `x⁻¹`, moments qui explosent) ?
- Rôle de la condition one-sided Lipschitz ; pourquoi `KΔt < 1` ; pourquoi aucune restriction si K ≤ 0
- D'où vient la condition `p < 4κθ/(3σ²)` ? (moments inverses de CIR)
- Rôle du **test de Feller** ; que se passe-t-il si `2κθ < σ²` ?
- Différence convergence forte / faible ; pourquoi l'ordre fort compte pour le MLMC
- Lien LBE ↔ Milstein drift-implicite
- Pourquoi la méthode ne se généralise-t-elle pas facilement en dimension > 1 ?
- Comment avez-vous estimé l'ordre de convergence ? Quelles sources d'erreur (MC, référence approchée) ?
- + questions générales sur le cours : Itô, existence/unicité, EM, Milstein, stabilité, convergence faible, Feynman–Kac…

---

## 7. Suivi

| Jalon | Date | Statut |
|---|---|---|
| Lancement | dim. 6 déc. | ☐ |
| J1 — E1 reproduit + fiches de lecture | dim. 13 déc. | ☐ |
| J2 — Figures v1 + plan figé | dim. 20 déc. | ☐ |
| J3 — Brouillon complet | dim. 27 déc. | ☐ |
| Gel du rapport | sam. 2 janv. | ☐ |
| **Dépôt Moodle** | **dim. 3 janv.** | ☐ |
| Slides v1 (chacun) | `<J−14>` | ☐ |
| Oraux blancs ×3 | `<J−10, J−5, J−2>` | ☐ |
| **Oral** | `<date>` | ☐ |
