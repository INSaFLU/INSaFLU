import os
import sqlite3
from contextlib import closing
from datetime import datetime

import pandas as pd
from django.contrib.auth.models import User
from django.core.management.base import BaseCommand
from django.db.models import F

from constants.constants import Televir_Metadata_Constants
from managing_files.models import ProcessControler
from pathogen_identification.models import (ReferenceSource,
                                            ReferenceSourceFile,
                                            ReferenceSourceFileMap,
                                            ReferenceTaxid)
from pathogen_identification.utilities.entrez_wrapper import EntrezWrapper
from utils.process_SGE import ProcessSched
from utils.utils import Utils


def return_zgrep(file, pattern, filter=None):

    if filter:
        cmd = f"zgrep {pattern} {file} | {filter}"
    else:
        cmd = f"zgrep {pattern} {file}"

    return cmd


def find_pattern_in_file(file, pattern, filter=None):
    """
    Return result of zgrep pattern file
    """

    cmd = return_zgrep(file, pattern, filter)

    result = os.popen(cmd).read()
    result = result.split("\n")

    return [line for line in result if line]


def find_pattern_multiple_files(files, pattern, filter=None):
    """
    Return result of zgrep pattern file
    """

    cmd = f"zgrep {pattern} {' '.join(files)}"

    result = os.popen(cmd).read()
    result = result.split("\n")
    return [line for line in result if line]


def extract_file_accids(file, output_file, pattern_include="", pattern_exclude=""):
    cmd = f"zgrep {pattern_include} {file} {pattern_exclude} | cut -f1 -d' ' | sort | uniq > {output_file}"
    os.system(cmd)
    # to dict
    with open(output_file, "r") as f:
        accids = f.readlines()
    return {accid.strip().split(":")[0].replace(">", ""): 0 for accid in accids}


ACCESSION_TABLES = {
    "protein": "protein_accessions",
    "nuc": "nucleotide_accessions",
}

ENTREZ_DB_BY_SEQ_TYPE = {
    "protein": "protein",
    "nuc": "nuccore",
}

METADATA_COLUMNS = (
    "db_key",
    "seq_type",
    "version",
    "fingerprint",
    "source_url",
    "state",
    "row_count",
    "taxid_count",
    "updated_at",
)


def open_accession_db(path):
    if not os.path.isfile(path):
        raise FileNotFoundError(f"TELEVIR accession database not found: {path}")
    return sqlite3.connect(f"file:{os.path.abspath(path)}?mode=ro", uri=True)


def load_accession_rows(accession_db_paths):
    frames = []
    for seq_type, db_path in accession_db_paths.items():
        table = ACCESSION_TABLES.get(seq_type)
        if table is None:
            continue
        with closing(open_accession_db(db_path)) as conn:
            try:
                frame = pd.read_sql_query(
                    f"""
                    SELECT dbs AS db_key, acc, taxid, file, acc_in_file
                    FROM {table}
                    WHERE acc IS NOT NULL AND taxid IS NOT NULL AND file IS NOT NULL
                    """,
                    conn,
                )
            except sqlite3.DatabaseError as exc:
                raise RuntimeError(
                    f"Could not read TELEVIR accession table {table} from {db_path}: {exc}"
                ) from exc
        frame["seq_type"] = seq_type
        frames.append(frame)
    columns = ["db_key", "acc", "taxid", "file", "acc_in_file", "seq_type"]
    if not frames:
        return pd.DataFrame(columns=columns)
    return pd.concat(frames, ignore_index=True)[columns]


def load_accession_metadata(accession_db_paths):
    metadata = {}
    for db_path in accession_db_paths.values():
        with closing(open_accession_db(db_path)) as conn:
            try:
                rows = conn.execute(
                    """
                    SELECT db_key, seq_type, version, fingerprint, source_url, state,
                           row_count, taxid_count, updated_at
                    FROM accession_metadata
                    """
                ).fetchall()
            except sqlite3.DatabaseError as exc:
                raise RuntimeError(
                    f"Could not read TELEVIR accession metadata from {db_path}: {exc}"
                ) from exc
        for row in rows:
            entry = dict(zip(METADATA_COLUMNS, row))
            metadata[(entry["seq_type"], entry["db_key"])] = entry
    return metadata


def parse_db_timestamp(value):
    if not value:
        return None
    try:
        return datetime.strptime(str(value), "%Y-%m-%d %H:%M:%S")
    except ValueError:
        return None


def build_file_metadata_map(accid_file_df, accession_metadata):
    file_metadata = {}
    if accid_file_df.empty:
        return file_metadata
    pairs = accid_file_df[["file", "seq_type", "db_key"]].drop_duplicates()
    for file_str, group in pairs.groupby("file", sort=False):
        candidates = [
            accession_metadata[(row.seq_type, row.db_key)]
            for row in group.itertuples(index=False)
            if (row.seq_type, row.db_key) in accession_metadata
        ]
        if not candidates:
            continue
        candidates.sort(key=lambda entry: entry.get("updated_at") or "")
        file_metadata[file_str] = candidates[-1]
    return file_metadata


def accession_metadata_fields(entry):
    if not entry:
        return {}
    return {
        "accession_version": entry.get("version"),
        "accession_fingerprint": entry.get("fingerprint"),
        "accession_state": entry.get("state"),
        "accession_source_url": entry.get("source_url"),
        "accession_updated_at": parse_db_timestamp(entry.get("updated_at")),
    }


def print_accession_versions(accession_metadata):
    for (seq_type, db_key), entry in sorted(
        accession_metadata.items(),
        key=lambda item: (str(item[0][0] or ""), str(item[0][1] or "")),
    ):
        print(
            f"TELEVIR accession source {seq_type}/{db_key}: "
            f"version={entry.get('version') or '-'} "
            f"state={entry.get('state') or '-'} "
            f"fingerprint={entry.get('fingerprint') or '-'} "
            f"updated_at={entry.get('updated_at') or '-'} "
            f"rows={entry.get('row_count') or 0} "
            f"with_taxid={entry.get('taxid_count') or 0} "
            f"source={entry.get('source_url') or '-'}"
        )


class Command(BaseCommand):
    help = "deploy run"

    def add_arguments(self, parser):
        parser.add_argument(
            "--user_id",
            type=int,
            help="user id",
            default=1,
        )

        parser.add_argument(
            "-o",
            "--outdir",
            type=str,
            help="output directory",
        )

        parser.add_argument(
            "--curate",
            action="store_true",
            help="curate references",
        )

        parser.add_argument(
            "--force",
            action="store_true",
            help="force update references",
        )

    def handle(self, *args, **options):
        ###
        # get user
        user = User.objects.get(pk=options["user_id"])
        utils: Utils = Utils()
        process_controler = ProcessControler()

        process_SGE = ProcessSched()

        reference_update_running = ProcessControler.objects.filter(
            name=process_controler.get_name_televir_reference_update(1),
            is_running=True,
        ).exists()

        if reference_update_running and not options["force"]:
            print(
                "Reference update is already running. Use --force to override and run again."
            )
            return
        
        #############
        ### SETUP ###
        process_SGE.set_process_controlers(
            user,
            process_controler.get_name_televir_reference_update(user_pk=user.pk),
            0,
        )

        process_SGE.set_process_controler(
            user,
            process_controler.get_name_televir_reference_update(
                user_pk=user.pk,
            ),
            ProcessControler.FLAG_RUNNING,
        )

        try:
            outdir = utils.get_temp_dir()
            os.makedirs(outdir, exist_ok=True)
            metadadata_constants = Televir_Metadata_Constants()

            # entrez direct interface
            entrez_connection = EntrezWrapper(
                user,
                bindir=metadadata_constants.get_software_bin_directory("entrez_direct"),
                outdir=outdir,
                outfile="entrez_output.tsv",
                query_type="fetch_accession_description",
                chunksize=500,
            )

            # accids on file
            accession_db_paths = metadadata_constants.accession_db_paths
            accid_file_df = load_accession_rows(accession_db_paths)
            accession_metadata = load_accession_metadata(accession_db_paths)
            file_metadata = build_file_metadata_map(accid_file_df, accession_metadata)
            print_accession_versions(accession_metadata)

            print(f"Number of accids on file: {len(accid_file_df)}")

            files = accid_file_df.file.unique().tolist()
            viros_file = [file for file in files if "virosaurus" in file]

            if len(viros_file) == 0:
                ignore_dict = {}
            else:
                viros_file = viros_file[0]

                ignore_dict = extract_file_accids(
                    os.path.join(
                        Televir_Metadata_Constants.SOURCE["REF_FASTA"],
                        viros_file,
                    ),
                    os.path.join(outdir, "ignore_accids.txt"),
                    "GENE",
                )

            if options["curate"] is False:
                entrez_descriptions = []
                for (file_source, db_key, seq_type), file_df in accid_file_df.groupby(
                    ["file", "db_key", "seq_type"]
                ):

                    file_descriptor = entrez_connection.run_entrez_query(
                        query_list=file_df.acc.unique().tolist(),
                        db=ENTREZ_DB_BY_SEQ_TYPE.get(seq_type, "nuccore"),
                    )
                    file_descriptor["file"] = file_source
                    entrez_descriptions.append(file_descriptor)

                entrez_descriptions = pd.concat(entrez_descriptions, ignore_index=True)

                if accid_file_df["acc"].notna().any() and entrez_descriptions.empty:
                    raise RuntimeError(
                        "Entrez returned no descriptions for the accessions on file"
                    )

            else:
                entrez_descriptions = pd.DataFrame(
                    list(
                        ReferenceSourceFileMap.objects.select_related(
                            "reference_source",
                            "reference_source__taxid",
                            "reference_source_file",
                        )
                        .filter(
                            reference_source__accid__isnull=False,
                            reference_source__taxid__taxid__isnull=False,
                            reference_source_file__file__isnull=False,
                        )
                        .distinct()
                        .values(
                            accession=F("reference_source__accid"),
                            description=F("reference_source__description"),
                            taxid=F("reference_source__taxid__taxid"),
                            file=F("reference_source_file__file"),
                        )
                    )
                )

            print("Retrieved entrez descriptions")
            print(f"Number of entrez descriptions: {len(entrez_descriptions)}")

            # Fetch and persist taxonomic lineages
            print("Fetching taxonomic lineages...")
            try:
                lineages = entrez_connection.fetch_lineages(
                    entrez_descriptions["taxid"].astype(str).unique().tolist()
                )
                taxon_map = entrez_connection.persist_lineages(lineages)
                print(f"Successfully persisted {len(taxon_map)} taxon nodes")
            except Exception as e:
                print(f"Warning: Could not fetch/persist lineages: {e}")
                lineages = {}
                taxon_map = {}

            print("Registering entrez descriptions")

            d = 0

            # raise Exception("Debugging point reached")

            for taxid_str, taxid_df in entrez_descriptions.groupby("taxid"):
                if pd.isna(taxid_str):
                    print("Skipping NaN taxid")
                    continue
                taxid_str = str(int(taxid_str))

                try:
                    ref_taxid = ReferenceTaxid.objects.get(taxid=taxid_str)
                except ReferenceTaxid.DoesNotExist:
                    ref_taxid = ReferenceTaxid.objects.create(taxid=taxid_str)

                # Link ReferenceTaxid to taxonomy hierarchy if possible
                if lineages.get(taxid_str) is not None:
                    try:
                        entrez_connection.link_referencetaxid_to_lineage(
                            taxid_str,
                            lineages[taxid_str],
                            taxon_map
                        )
                    except Exception as e:
                        print(f"Warning: Could not link ReferenceTaxid {taxid_str} to lineage: {e}")


                for _, row in taxid_df.iterrows():
                    if pd.isna(row.accession):
                        print("Skipping NaN accession")
                        continue

                    if pd.isna(row.description):
                        print("Skipping NaN description")
                        continue

                    if pd.isna(row.file):
                        print("Skipping NaN file")
                        continue

                    ### register a log every 1000 accids
                    d += 1

                    if d % 1000 == 0:
                        print(f"Taxid: {taxid_str}")
                        print(f"Number of taxids processed: {d}")

                    accid_str = row.accession
                    simple_accid = accid_str.split(".")[0]

                    description = row.description

                    if len(description) > 300:
                        description = description[:300]

                    file_str = row.file

                    if (
                        ignore_dict.get(simple_accid, None) is not None
                        and options["curate"] is False
                        and "viros" in file_str
                    ):

                        ref_source = ReferenceSource.objects.filter(accid=accid_str)

                        viro_maps = ReferenceSourceFileMap.objects.filter(
                            reference_source__accid=accid_str,
                            reference_source_file__file=file_str,
                        )
                        viro_maps.delete()

                        any_left = ReferenceSourceFileMap.objects.filter(
                            reference_source__accid=accid_str,
                        )

                        if ref_source and not any_left.exists():
                            ref_source.delete()

                        continue

                    ref_source = ReferenceSource.objects.filter(accid=accid_str)

                    # Build lineage_path from lineages dict
                    lineage_path = ""
                    if lineages.get(taxid_str, None) is not None:
                        lineage_nodes = lineages[taxid_str]
                        names = [node.name for node in lineage_nodes]
                        lineage_path = " > ".join(filter(None, names))

                    if ref_source.exists() is False:
                        ref_source = ReferenceSource.objects.create(
                            accid=accid_str,
                            description=description,
                            taxid=ref_taxid,
                            lineage_path=lineage_path,
                        )

                    elif ref_source.count() > 1:

                        ref_source.delete()

                        ref_source = ReferenceSource.objects.create(
                            accid=accid_str,
                            description=description,
                            taxid=ref_taxid,
                            lineage_path=lineage_path,
                        )

                    else:
                        ref_source = ref_source.first()

                        if lineage_path:
                            ref_source.lineage_path = lineage_path
                        ref_source.save()


                    # get reference source file
                    metadata_fields = accession_metadata_fields(file_metadata.get(file_str))
                    try:
                        ref_source_file = ReferenceSourceFile.objects.get(file=file_str)
                    except ReferenceSourceFile.DoesNotExist:
                        ref_source_file = ReferenceSourceFile.objects.create(
                            file=file_str,
                            **metadata_fields,
                        )
                    else:
                        if metadata_fields and any(
                            getattr(ref_source_file, field) != value
                            for field, value in metadata_fields.items()
                        ):
                            for field, value in metadata_fields.items():
                                setattr(ref_source_file, field, value)
                            ref_source_file.save(update_fields=list(metadata_fields))

                    # description = entrez_connection

                    try:
                        _ = ReferenceSourceFileMap.objects.get(
                            reference_source=ref_source,
                            reference_source_file=ref_source_file,
                        )

                    except ReferenceSourceFileMap.DoesNotExist:
                        _ = ReferenceSourceFileMap.objects.create(
                            reference_source=ref_source,
                            reference_source_file=ref_source_file,
                        )
        except Exception as e:
            print(e)
            import traceback
            traceback.print_exc()
            process_SGE.set_process_controler(
                user,
                process_controler.get_name_televir_reference_update(
                    user_pk=user.pk,
                ),
                ProcessControler.FLAG_ERROR,
            )
            return

        process_SGE.set_process_controler(
            user,
            process_controler.get_name_televir_reference_update(
                user_pk=user.pk,
            ),
            ProcessControler.FLAG_FINISHED,
        )
