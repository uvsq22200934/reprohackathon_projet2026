#!/usr/bin/env bash

# PROJET 2 - RNA-seq Toxoplasma gondii
# Lancement du workflow avec Snakemake et Docker
#
# Utilisation :
# ./run.sh           Exécuter le workflow complet
# ./run.sh --dry-run Vérifier le workflow sans l'exécuter

set -euo pipefail

# Se placer dans le répertoire du projet
cd "$(dirname "$0")"

# Nombre maximal de cœurs
CORES=2

# Vérification des dépendances
for command in docker snakemake; do
    if ! command -v "$command" >/dev/null 2>&1; then
        echo "Erreur : $command n'est pas installé."
        exit 1
    fi
done

# Vérification de Docker
docker info >/dev/null 2>&1 || {
    echo "Erreur : Docker n'est pas accessible."
    exit 1
}

# Vérification des fichiers nécessaires
for file in Snakefile config/samples.tsv; do
    if [[ ! -f "$file" ]]; then
        echo "Erreur : fichier manquant : $file"
        exit 1
    fi
done

# Exécution du workflow
snakemake --cores "$CORES" --printshellcmds "$@"

echo "Fin du script."
