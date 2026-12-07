# Analyses complémentaires à produire — publication complète
# REENTRY-BIO — priorités et effort estimé

## Priorité 1 — indispensables pour la crédibilité

### 1.1 Sensibilité A/Ea (pyrolyse)
- **Objectif** : montrer que la hiérarchie des seuils est robuste à l'incertitude cinétique
- **Méthode** : balayer A ∈ [10¹², 10¹⁴] s⁻¹ et Ea ∈ [150, 250] kJ/mol (Level 1 suffit, rapide)
- **Sortie** : heatmap seuil d50(A, Ea) — figure log-log
- **Effort** : 1 script, ~5 min de calcul
- **Statut** : à coder (facile, réutilise level1/)

### 1.2 Cinétiques de matériaux réels
- **Objectif** : remplacer le proxy cellulose par des polymères spatiaux
- **Méthode** : recherche bibliographique TGA (Kapton, époxy, composites, MLI)
- **Sortie** : tableau Ea/A par matériau, heatmaps comparatives
- **Effort** : 2-3 jours de biblio + 1 run par matériau
- **Statut** : recherche à lancer

### 1.3 Validation croisée explicite
- **Objectif** : tableau confrontant les prédictions aux 3 endpoints expérimentaux
- **Méthode** : pour chaque cas (fusée-sonde, STONE, Columbia), calculer S prédit vs observé
- **Sortie** : Tab. 3 de la publication
- **Effort** : 1 jour (recalcul des conditions exactes de chaque endpoint)
- **Statut** : à faire après 1.2

## Priorité 2 — renforcent le papier

### 2.1 Fragmentation simple
- **Objectif** : étendre Eq. 1 avec une distribution de tailles de fragments
- **Méthode** : loi de puissance N(>d) ∝ d^(-α) (α ≈ 2-3, littérature break-up)
- **Sortie** : M_bio avec et sans fragmentation
- **Effort** : 1 script + discussion
- **Statut** : à coder

### 2.2 Oxydation
- **Objectif** : ajouter une cinétique d'oxydation à la pyrolyse
- **Méthode** : recherche biblio (oxydation polymères en régime hypersonique)
- **Sortie** : heatmap S avec/sans oxydation
- **Effort** : dépend de la littérature disponible
- **Statut** : recherche préliminaire d'abord

### 2.3 Level 2 sphérique
- **Objectif** : géométrie sphérique (plus réaliste qu'un plan pour les fragments)
- **Méthode** : FiPy avec coordonnées sphériques (Grid1D sphérique)
- **Sortie** : comparaison plan vs sphère
- **Effort** : 1 jour (modification du maillage)
- **Statut** : FiPy le supporte, à tester

## Priorité 3 — extensions (post-soumission)

### 3.1 Couplage atmosphérique
- **Objectif** : injecter les produits d'ablation organique dans un modèle atmosphérique
- **Méthode** : couplage avec GEOS-Chem (cf. [2] Barker)
- **Effort** : collaboration nécessaire

### 3.2 Validation expérimentale
- **Objectif** : proposer une campagne d'échantillonnage stratosphérique
- **Méthode** : discussion avec Murphy et al. [1] ou équivalent
- **Effort** : proposition de mission
