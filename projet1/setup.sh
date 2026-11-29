#!/bin/bash
set -e

# Installation des dépendances nécessaires
sudo apt-get update
sudo apt-get install -y python3-venv curl

# Création de l'environnement virtuel
python3 -m venv "$HOME/snakemake-env"

# Installation de Snakemake
"$HOME/snakemake-env/bin/python" -m pip install \
    "snakemake==7.32.4" \
    "pulp==2.7.0"

echo "Installation terminée !"
echo "Pour utiliser Snakemake :"
echo "source ~/snakemake-env/bin/activate"
