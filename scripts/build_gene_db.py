"""
Build the gene database from NCBI.
"""
import requests
import json
import time
import pickle
from pathlib import Path
from typing import Dict, List
import argparse

class GeneDatabase:
    """Builds and stores a searchable gene database from NCBI."""

    def __init__(self, output_dir: str = "gene_database"):
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(exist_ok=True)
        self.genes = []

    def fetch_human_genes(self):
        """Fetch all human gene symbols from NCBI Gene."""
        print("Fetching human gene list from NCBI...")

        # Search for all human genes
        search_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        params = {
            "db": "gene",
            "term": '"Homo sapiens"[Organism] AND alive[prop] AND "matches ensembl"[Properties] AND alive[prop]',
            "retmax": 100000,
            "retmode": "json"
        }

        response = requests.get(search_url, params=params)
        data = response.json()
        gene_ids = data['esearchresult']['idlist']
        print(f"Found {len(gene_ids)} human genes")

        return gene_ids

    def fetch_gene_details(self, gene_ids: List[str], batch_size: int = 200):
        """Fetch detailed information for genes in batches."""
        print(f"Fetching gene details in batches of {batch_size}...")

        summary_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"

        for i in range(0, len(gene_ids), batch_size):
            batch = gene_ids[i:i+batch_size]
            print(f"Processing batch {i//batch_size + 1}/{(len(gene_ids)-1)//batch_size + 1}")

            params = {
                "db": "gene",
                "id": ",".join(batch),
                "retmode": "json"
            }

            try:
                response = requests.get(summary_url, params=params, timeout=30)
                data = response.json()

                for gene_id in batch:
                    if gene_id in data['result']:
                        gene_data = data['result'][gene_id]

                        # Extract relevant fields
                        ensembl_id = gene_data.get("otherdbs", {}).get("Ensembl", "")
                        symbol = gene_data.get('name', '')
                        description = gene_data.get('description', '')
                        summary = gene_data.get('summary', '')
                        other_aliases = gene_data.get('otheraliases', '').split(', ') if gene_data.get('otheraliases') else []
                        other_designations = gene_data.get('otherdesignations', '').split('|') if gene_data.get('otherdesignations') else []

                        # Combine all synonyms
                        synonyms = list(set(other_aliases + other_designations))
                        synonyms = [s.strip() for s in synonyms if s.strip() and s.strip() != symbol]

                        self.genes.append({
                            "gene_id": gene_id,
                            "ensembl_id": ensembl_id,
                            "symbol": symbol,
                            "description": description,
                            "summary": summary,
                            "synonyms": synonyms,
                            "search_text": self._create_search_text(symbol, description, summary, synonyms)  # or rename to synonym_text
                        })
                time.sleep(0.1)  # Rate limiting

            except Exception as e:
                print(f"Error fetching batch: {e}")
                continue

    def _create_search_text(self, symbol: str, description: str, summary: str, synonyms: List[str]) -> str:
        """Create searchable text using only synonyms for semantic search."""
        if not synonyms:
            # Fallback: if no synonyms exist, include symbol and description
            return f"{symbol} {description}"
        return " ".join(synonyms)


    def save(self):
        """Save gene database and FAISS index."""
        print("Saving gene database...")

        # Save gene data
        gene_file = self.output_dir / "genes.json"
        with open(gene_file, 'w', encoding='utf-8') as f:
            json.dump(self.genes, f, indent=2)

        # Save as pickle for faster loading
        pickle_file = self.output_dir / "genes.pkl"
        with open(pickle_file, 'wb') as f:
            pickle.dump(self.genes, f)

        # Create symbol lookup dictionary
        symbol_lookup = {}
        for gene in self.genes:
            symbol = gene['symbol'].upper()
            symbol_lookup[symbol] = gene

        symbol_file = self.output_dir / "symbol_lookup.pkl"
        with open(symbol_file, 'wb') as f:
            pickle.dump(symbol_lookup, f)

        print(f"Database saved to {self.output_dir}")
        print(f"Total genes: {len(self.genes)}")
        print(f"Total symbols in lookup: {len(symbol_lookup)}")

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output_dir", default="gene_database")
    args = parser.parse_args()

    db = GeneDatabase(output_dir=args.output_dir)
    gene_ids = db.fetch_human_genes()
    db.fetch_gene_details(gene_ids)
    db.save()

    print("Gene database build complete!")
