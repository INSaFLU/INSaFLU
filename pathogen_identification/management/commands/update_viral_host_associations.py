import os
import subprocess

import pandas as pd
from django.core.management.base import BaseCommand
from django.db import transaction

from constants.constants import Televir_Metadata_Constants
from pathogen_identification.models import Taxon, ViralHostAssociation

VIRUSES_TAXID = 10239

DATASETS_FIELDS = "virus-tax-id,virus-name,accession,host-name,host-tax-id,lab-host"
TSV_COLUMNS = [
    "virus_taxid",
    "virus_name",
    "accession",
    "host_name",
    "host_taxid",
    "lab_host",
]


def select_viral_taxids() -> list:
    """
    Taxids whose parent chain (Taxon.parent) reaches the Viruses taxid (10239).
    """
    parent_of = dict(Taxon.objects.values_list("taxid", "parent__taxid"))

    viral = []
    for taxid in parent_of:
        current = taxid
        seen = set()
        while current is not None and current not in seen:
            if current == VIRUSES_TAXID:
                viral.append(taxid)
                break
            seen.add(current)
            current = parent_of.get(current)

    return sorted(set(viral) | {VIRUSES_TAXID})


def fetch_host_tsv(datasets_bin: str, dataformat_bin: str, taxid_file: str, out_tsv: str) -> None:
    """
    Run NCBI Datasets + dataformat, writing raw TSV to out_tsv.
    """
    cmd = (
        f"{datasets_bin} summary virus genome taxon "
        f"--inputfile {taxid_file} --as-json-lines | "
        f"{dataformat_bin} tsv virus-genome --fields {DATASETS_FIELDS} "
        f"> {out_tsv}"
    )
    result = subprocess.run(
        ["bash", "-o", "pipefail", "-c", cmd],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(f"datasets pipeline failed: {result.stderr.strip()}")


def normalize_host_tsv(tsv_path: str) -> pd.DataFrame:
    """
    Read raw dataformat TSV and aggregate to one row per distinct
    (virus taxid, host taxid, host name, lab host) with accession counts.
    Records without host information are kept as NULL-host rows.
    """
    df = pd.read_csv(tsv_path, sep="\t", dtype=str, keep_default_na=False)
    df.columns = TSV_COLUMNS

    df["host_taxid"] = df["host_taxid"].replace("", None)
    df["host_name"] = df["host_name"].replace("", None)
    df["lab_host"] = df["lab_host"].replace("", None)
    df["virus_taxid"] = df["virus_taxid"].astype(int)
    df["host_taxid"] = df["host_taxid"].apply(lambda x: int(float(x)) if x else None)

    grouped = (
        df.groupby(
            ["virus_taxid", "host_taxid", "host_name", "lab_host"],
            dropna=False,
            as_index=False,
        )
        .agg(
            virus_name=("virus_name", "first"),
            accession_count=("accession", "nunique"),
        )
    )
    return grouped


class Command(BaseCommand):
    help = "Refresh viral taxid -> host associations from NCBI Virus (Datasets)"

    def add_arguments(self, parser):
        metadata_constants = Televir_Metadata_Constants()
        parser.add_argument(
            "--datasets_bin",
            type=str,
            default=metadata_constants.get_software_binary("datasets"),
            help="path to NCBI datasets binary",
        )
        parser.add_argument(
            "--dataformat_bin",
            type=str,
            default=metadata_constants.get_software_binary("dataformat"),
            help="path to NCBI dataformat binary",
        )
        parser.add_argument(
            "-o",
            "--outdir",
            type=str,
            required=True,
            help="working directory for taxid list and raw TSV",
        )

    def handle(self, *args, **options):
        outdir = options["outdir"]
        os.makedirs(outdir, exist_ok=True)

        taxids = select_viral_taxids()
        self.stdout.write(f"Viral taxids selected: {len(taxids)}")

        taxid_file = os.path.join(outdir, "viral_taxids.txt")
        raw_tsv = os.path.join(outdir, "virus_hosts_raw.tsv")

        with open(taxid_file, "w") as f:
            f.write("\n".join(str(t) for t in taxids) + "\n")

        fetch_host_tsv(options["datasets_bin"], options["dataformat_bin"], taxid_file, raw_tsv)

        grouped = normalize_host_tsv(raw_tsv)
        self.stdout.write(f"Distinct host associations: {len(grouped)}")

        def _clean(value):
            return None if pd.isna(value) else value

        touched_ids = []
        with transaction.atomic():
            for row in grouped.itertuples(index=False):
                host_taxid = _clean(row.host_taxid)
                obj, _ = ViralHostAssociation.objects.update_or_create(
                    virus_taxid=int(row.virus_taxid),
                    host_taxid=int(host_taxid) if host_taxid is not None else None,
                    host_name=_clean(row.host_name),
                    lab_host=_clean(row.lab_host),
                    defaults={
                        "virus_name": _clean(row.virus_name),
                        "accession_count": int(row.accession_count),
                    },
                )
                touched_ids.append(obj.pk)

            # refresh: drop associations for these viruses that were not returned this run
            ViralHostAssociation.objects.filter(
                virus_taxid__in=taxids
            ).exclude(pk__in=touched_ids).delete()

        self.stdout.write("Done")
