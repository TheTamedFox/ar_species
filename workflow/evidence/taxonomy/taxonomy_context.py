"""Taxonomic context and native input correspondence.

Load only required taxonomy lineages; keep evidence availability separate
from classification and hit counts. No host inference is performed here.
"""

from collections import Counter
from pathlib import Path


# Selective NCBI taxonomy lookup.

class TaxonomyLookup:

    """Cache lineage and relationship information for required taxids."""
    def __init__(self, parents, ranks, names):
        """Store the selected taxonomy records and initialize the lineage cache."""
        self.parents = parents
        self.ranks = ranks
        self.names = names
        self._lineages = {}

    def lineage(self, taxid):
        """Return the taxid-to-root chain, or None if incomplete."""
        taxid = int(taxid)

        if taxid in self._lineages:
            return self._lineages[taxid]

        original = taxid
        chain = []
        seen = set()

        while taxid in self.parents:
            if taxid in seen:
                raise ValueError(
                    f"Taxonomy cycle involving {taxid}"
                )

            chain.append(taxid)
            seen.add(taxid)

            parent = self.parents[taxid]

            if parent == taxid:
                result = tuple(chain) if taxid == 1 else None
                self._lineages[original] = result
                return result

            taxid = parent

        self._lineages[original] = None
        return None

    def metadata(self, taxid):
        """Report taxonomic metadata and distinguish unavailable information."""
        taxid = int(taxid)
        chain = self.lineage(taxid)

        return {
            "taxid": taxid,
            "name": self.names.get(taxid, ""),
            "rank": self.ranks.get(taxid, ""),
            "lineage": chain,
            "status": (
                "taxid_unavailable"
                if taxid not in self.parents else
                "incomplete_lineage"
                if chain is None else
                "scientific_name_unavailable"
                if taxid not in self.names else
                "available"
            ),
        }

    def relationship(self, assigned, other):
        """Compare complete lineages and return their relationship and common ancestor."""
        assigned = int(assigned)
        other = int(other)

        a = self.lineage(assigned)
        b = self.lineage(other)

        if a is None or b is None:
            return "taxonomy_unavailable", None

        b_set = set(b)

        common = next(
            (taxid for taxid in a if taxid in b_set),
            None
        )

        if assigned == other:
            relation = "same_taxid"
        elif assigned in b_set:
            relation = "other_descendant"
        elif other in a:
            relation = "other_ancestor"
        else:
            relation = "different_branches"

        return relation, common


def load_taxonomy(nodes_path, names_path, required_taxids):
    """Load required taxids and ancestors, retaining only scientific names."""
    required = {
        int(taxid) for taxid in required_taxids
        if int(taxid) > 0
    }

    parents = {}
    ranks = {}
    names = {}
    missing = set()

    pending = set(required)

    # Scan for successive ancestor sets without loading the complete node table.
    while pending:
        found = set()

        with Path(nodes_path).open(encoding="utf-8") as handle:
            for line in handle:
                taxid_text, separator, remainder = line.partition("|")

                if not separator:
                    raise ValueError("Malformed taxonomy node")

                taxid = int(taxid_text.strip())

                if taxid not in pending:
                    continue

                parent, rank, *_ = remainder.split("|", 2)

                parents[taxid] = int(parent.strip())
                ranks[taxid] = rank.strip()

                found.add(taxid)

                if found == pending:
                    break

        missing.update(pending - found)

        pending = (
            set(parents.values())
            - set(parents)
            - missing
        )

    if parents:
        with Path(names_path).open(encoding="utf-8") as handle:
            for line in handle:
                taxid_text, separator, remainder = line.partition("|")

                if not separator:
                    raise ValueError("Malformed taxonomy name")

                taxid = int(taxid_text.strip())

                if taxid not in parents:
                    continue

                name, _, category, *_ = remainder.split("|", 3)

                if category.strip() == "scientific name":
                    names[taxid] = name.strip()

    result = TaxonomyLookup(parents, ranks, names)

    for taxid in required:
        result.lineage(taxid)

    return result


# Native input correspondence and assessment availability.

def read_selected_ids(path):
    """Read unique scaffold identifiers from the selected FASTA."""
    identifiers = set()

    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue

            fields = line[1:].split()

            if not fields:
                raise ValueError("Empty selected FASTA identifier")

            identifier = fields[0]

            if identifier in identifiers:
                raise ValueError(
                    f"Duplicate selected scaffold: {identifier}"
                )

            identifiers.add(identifier)

    return identifiers


def read_blast_hit_counts(path):
    """Count native BLAST alignments by scaffold from eleven-field records."""
    counts = Counter()

    with Path(path).open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue

            fields = line.rstrip("\r\n").split("\t")

            if len(fields) != 11 or not fields[0]:
                raise ValueError(
                    f"Malformed native BLAST line {number}"
                )

            counts[fields[0]] += 1

    return counts


def derive_blast_assessments(
    scaffolds, selected, completed_blast_counts
):
    """None means completed BLAST evidence is unavailable."""

    known = set(scaffolds)
    selected = set(selected)

    if selected - known:
        raise ValueError("Selected scaffolds without analytical records")

    if completed_blast_counts is not None:
        if set(completed_blast_counts) - selected:
            raise ValueError("BLAST hits outside selected scaffolds")

        if any(
            not isinstance(count, int) or count <= 0
            for count in completed_blast_counts.values()
        ):
            raise ValueError("Invalid native BLAST hit count")

    return {
        scaffold: (
            "not_assessed"
            if scaffold not in selected else
            "unavailable"
            if completed_blast_counts is None else
            "assessed"
        )
        for scaffold in scaffolds
    }


def check_complete_taxonomy_inputs(
    scaffolds, selected, kraken, blast_counts
):
    """Strict correspondence checks for completed production inputs."""

    assessments = derive_blast_assessments(
        scaffolds, selected, blast_counts
    )

    if kraken is None or blast_counts is None:
        raise ValueError("Required taxonomy analysis output unavailable")

    if set(kraken) != set(selected):
        raise ValueError(
            "Native Kraken2 records do not match selected scaffolds"
        )

    for identifier, scaffold in scaffolds.items():

        if identifier in selected:
            record = kraken[identifier]
            hit_count = blast_counts.get(identifier, 0)

            expected = {
                "Taxonomy_analysis_status": "available",
                "Kraken2_status": record["status"],
                "Kraken2_taxid": str(record["assigned"]),
                "BLAST_status":
                    "hits" if hit_count else "no_hits",
                "BLAST_hit_count": str(hit_count),
            }

        else:
            expected = {
                "Taxonomy_analysis_status": "excluded_by_cutoff",
                "Kraken2_status": "",
                "Kraken2_taxid": "",
                "BLAST_status": "excluded_by_cutoff",
                "BLAST_hit_count": "",
            }

        for field, value in expected.items():
            observed = str(scaffold[field])

            if observed != value:
                raise ValueError(
                    f"Taxonomy status mismatch: {identifier}, "
                    f"{field}: {observed!r} != {value!r}"
                )

    return assessments
