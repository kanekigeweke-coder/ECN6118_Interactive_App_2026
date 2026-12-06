# Laboratoire ECN6118A
Python 3.11 ou 3.12 recommandé. Dans le dossier du projet :

```bash
python -m venv .venv
```
Windows PowerShell : `.venv\Scripts\Activate.ps1` (ou utiliser directement `.venv\Scripts\python.exe`). macOS/Linux : `source .venv/bin/activate`.

```bash
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Pour Streamlit Community Cloud : déposer le contenu du dossier dans un dépôt GitHub, puis sélectionner le dépôt, la branche et `app.py` comme fichier principal. Ne pas publier `.venv`.

Les paramètres sont illustratifs. Les chocs temporaires ont une date de fin connue dès l'annonce. Les trajectoires sont résolues sur un horizon fini de 180 périodes avec condition terminale sur l'état prédéterminé. Les directions stables affichées sont locales ; les loci verticaux de consommation suivent la convention du cours. Le curseur de date permet une exploration manuelle, pas une lecture automatique.

## V3
TP5 (2025, fichier source intitulé TP6) : choc de productivité ; TP7 : choc de taux d'intérêt. Les deux utilisent le même modèle d'ajustement du capital. Le graphique de transition utilise le capital hérité k_{t-1} et q_t ; les flèches suivent la convention pédagogique des loci. La simulation utilise k_t installé dans l'équation d'Euler. La date de fin des chocs temporaires est connue dès l'annonce. La condition terminale est une approximation à horizon fini (180 périodes).

## V4
Horizon interne de 900 périodes pour TP5/TP7 afin de réduire la distorsion de la condition terminale. Cadrage des chocs temporaires sur la trajectoire effective. Convention graphique du cours conservée.
