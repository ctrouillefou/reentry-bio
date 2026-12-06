#!/bin/bash
# setup_vm.sh — Installation REENTRY-BIO sur VM Ubuntu 22.04
# Usage: bash setup_vm.sh

set -e

echo "=== REENTRY-BIO — Setup VM ==="

# 1. Mise à jour
sudo apt update
sudo apt upgrade -y

# 2. Python et outils
sudo apt install -y python3-pip python3-venv git curl wget

# 3. Environnement virtuel
python3 -m venv ~/reentry-bio-env
source ~/reentry-bio-env/bin/activate

# 4. Dépendances Python
pip install --upgrade pip
pip install numpy scipy matplotlib

# 5. FiPy (pour Niveau 2, optionnel)
pip install fipy

# 6. Vérification
echo ""
echo "=== Vérification ==="
python3 -c "import numpy; print(f'numpy {numpy.__version__}')"
python3 -c "import scipy; print(f'scipy {scipy.__version__}')"
python3 -c "import matplotlib; print(f'matplotlib {matplotlib.__version__}')"
python3 -c "import fipy; print(f'fipy {fipy.__version__}')" 2>/dev/null || echo "fipy: non installé (optionnel)"

echo ""
echo "=== Setup terminé ==="
echo "Active l'environnement : source ~/reentry-bio-env/bin/activate"
echo "Puis lance : python3 reentry_bio_level1.py"
