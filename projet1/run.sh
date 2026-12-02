
#!/bin/bash
set -e

cd "$(dirname "$0")"



#pour trouver snakemake dans l'env viruel:
if [ -x "$HOME/snakemake-env/bin/snakemake" ]; then
    SNAKEMAKE="$HOME/snakemake-env/bin/snakemake"

elif command -v snakemake >/dev/null 2>&1; then
    SNAKEMAKE="$(command -v snakemake)"
else
    echo "ERREUR : Snakemake est introuvable."
    echo "Installez Snakemake"
    exit 1
fi



#vérif docker
if ! command -v docker >/dev/null 2>&1; then
    echo "ERREUR : Docker n'est pas installé."
    exit 1
fi


if ! docker info >/dev/null 2>&1; then
    echo "erreur"
    exit 1
fi

echo "La version de snakemake est:"
"$SNAKEMAKE" --version

# vérif workflow
echo "Vérification du workflow (dry-run)"
"$SNAKEMAKE" --snakefile Snakefile --dry-run --cores 4 --rerun-incomplete #rerun incomplet si jamais l'analyse s'arrete (si perte de connection par exemple)

# pour le lancement de l'analyse:
echo "Lancement de l'analyse"
"$SNAKEMAKE" --snakefile Snakefile --cores 4 --rerun-incomplete



echo "Fin du script. Les figures sont dans projet1/results/DESeq2."