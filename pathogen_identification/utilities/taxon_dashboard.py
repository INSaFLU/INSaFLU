from collections import defaultdict
from typing import Any, Dict, List, Optional, Tuple

from django.db.models import Count, Q
from django.urls import reverse

from pathogen_identification.models import (FinalReport, PIProject_Sample,
                                            ProjectTag, ProjectTagAssignment,
                                            ReferenceTaxid, Taxon)

SEARCH_TAXA_LIMIT = 50
REFERENCE_RANK_FIELDS = (
    ("tax_species", "species"),
    ("tax_genus", "genus"),
    ("tax_family", "family"),
    ("tax_order", "order"),
    ("tax_class", "class"),
    ("tax_phylum", "phylum"),
    ("tax_domain", "domain"),
)


class _Stats:
    """Accumulate non-null numeric values for mean/max summaries."""

    def __init__(self):
        self.count = 0
        self.total = 0.0
        self.maximum = None

    def add(self, value) -> None:
        """intent: Include one numeric observation in the running summary.
        constraints: None values are ignored; non-null values are cast to float.
        side-effects: Mutates count, total and maximum.
        """
        if value is None:
            return
        numeric = float(value)
        self.count += 1
        self.total += numeric
        if self.maximum is None or numeric > self.maximum:
            self.maximum = numeric

    @property
    def mean(self) -> Optional[float]:
        if self.count == 0:
            return None
        return self.total / self.count

    @property
    def max(self) -> Optional[float]:
        return self.maximum

    @property
    def total_value(self) -> float:
        return self.total


class _AggregateBucket:
    """Aggregate matched reports for an overall or per-project summary."""

    def __init__(self):
        self.reports = 0
        self.samples = set()
        self.projects = set()
        self.runs = set()
        self.control_reports = 0
        self.control_samples = set()
        self.mapped_reads = _Stats()
        self.coverage = _Stats()
        self.ref_proportion = _Stats()
        self.mapped_proportion = _Stats()
        self.windows_covered = _Stats()

    def add_report(self, report: FinalReport) -> None:
        """intent: Add a matched report's sample/project and mapping statistics to the bucket.
        constraints: Report must have loaded sample/project relations; missing metrics are ignored.
        side-effects: Mutates bucket counters, sets and metric accumulators.
        """
        self.reports += 1
        if report.run_id is not None:
            self.runs.add(report.run_id)
        if report.sample_id is not None:
            self.samples.add(report.sample_id)
        if report.sample and report.sample.project_id is not None:
            self.projects.add(report.sample.project_id)
        if report.sample and report.sample.is_control:
            self.control_samples.add(report.sample_id)
        if report.control_flag == FinalReport.CONTROL_FLAG_PRESENT:
            self.control_reports += 1
        self.mapped_reads.add(report.mapped_reads)
        self.coverage.add(report.coverage)
        self.ref_proportion.add(report.ref_proportion)
        self.mapped_proportion.add(report.mapped_proportion)
        parsed_windows = _parse_windows_covered(report.windows_covered)
        if parsed_windows is not None:
            self.windows_covered.add(parsed_windows[2])


def _round(value: Optional[float], digits: int = 3) -> Optional[float]:
    """
    intent: Round a numeric metric for JSON output while preserving missing values.
    constraints: Returns None when value is None.
    side-effects: none (pure).
    """
    if value is None:
        return None
    return round(float(value), digits)


def _total_int(stats: _Stats) -> int:
    """
    intent: Convert accumulated numeric observations into an integer total.
    constraints: Returns 0 when the stats accumulator has no observations.
    side-effects: none (pure).
    """
    if stats.count == 0:
        return 0
    return int(round(stats.total_value))


def _parse_windows_covered(window_value: Any) -> Optional[Tuple[int, int, float]]:
    """
    intent: Parse a 'covered/total' windows string into counts and a covered fraction.
    constraints: Returns None for missing, 'NA', malformed or non-positive totals.
    side-effects: none (pure).
    """
    if not window_value or "/" not in str(window_value):
        return None
    try:
        covered, total = str(window_value).split("/", 1)
        covered, total = int(covered), int(total)
    except (TypeError, ValueError):
        return None
    if total <= 0:
        return None
    return covered, total, covered / total


def _windows_covered_percent(window_value: Any) -> Optional[float]:
    """
    intent: Convert a covered/total windows string into a percentage.
    constraints: Returns None when the value cannot be parsed.
    side-effects: none (pure).
    """
    parsed = _parse_windows_covered(window_value)
    if parsed is None:
        return None
    return round(parsed[2] * 100, 1)


def _iso_datetime(value: Any) -> Optional[str]:
    """
    intent: Serialize a RunMain.last_modified-like value to ISO-8601 text.
    constraints: Returns None for missing values; non-datetime values fall back to str().
    side-effects: none (pure).
    """
    if value is None:
        return None
    if hasattr(value, "isoformat"):
        return value.isoformat()
    return str(value)


def resolve_project_tag_id(user, raw_tag_id: Any) -> Optional[int]:
    """
    intent: Validate an optional ProjectTag filter id for the current user.
    constraints: Blank/None yields None; provided values must be positive integers identifying an active tag owned by user; raises ValueError otherwise.
    side-effects: none (read-only).
    """
    if raw_tag_id is None:
        return None
    raw = str(raw_tag_id).strip()
    if raw == "":
        return None
    try:
        tag_id = int(raw)
    except (TypeError, ValueError) as exc:
        raise ValueError("Selected project tag is not available.") from exc
    if tag_id <= 0 or not ProjectTag.objects.filter(
        pk=tag_id, owner=user, is_deleted=False
    ).exists():
        raise ValueError("Selected project tag is not available.")
    return tag_id


def _scoped_reports(user, project_tag_id: Optional[int] = None) -> Any:
    """
    intent: Restrict FinalReport lookups to active samples in the user's non-deleted projects, optionally filtered by assigned ProjectTag.
    constraints: Excludes deleted/profile projects and deleted samples; project_tag_id must already be resolved for user.
    side-effects: none (read-only queryset construction).
    """
    queryset = FinalReport.objects.filter(
        sample__project__owner=user,
        sample__project__is_deleted=False,
        sample__project__is_profile=False,
        sample__is_deleted=False,
    )
    if project_tag_id is not None:
        project_ids = ProjectTagAssignment.objects.filter(
            tag_id=project_tag_id,
            tag__owner=user,
            tag__is_deleted=False,
            project__owner=user,
            project__is_deleted=False,
        ).values("project_id")
        queryset = queryset.filter(sample__project_id__in=project_ids)
    return queryset


def _taxonomy_for_taxids(taxids: List[str]) -> Dict[str, Dict[str, Optional[str]]]:
    """
    intent: Batch-resolve display names and ranks for report taxid strings.
    constraints: Prefers exact Taxon rows, then ReferenceTaxid lineage rank fields; missing entries are omitted.
    side-effects: none (read-only).
    """
    result: Dict[str, Dict[str, Optional[str]]] = {}
    numeric_map = {}
    for taxid in taxids:
        try:
            numeric_map[int(str(taxid).strip())] = taxid
        except (TypeError, ValueError):
            pass

    if numeric_map:
        for taxon in Taxon.objects.filter(taxid__in=list(numeric_map.keys())):
            key = numeric_map.get(taxon.taxid)
            if key is not None:
                result[key] = {"taxon_name": taxon.name, "rank": taxon.rank}

    missing = [taxid for taxid in taxids if taxid not in result]
    if not missing:
        return result

    refs = ReferenceTaxid.objects.filter(taxid__in=missing).select_related(
        *[field for field, _rank in REFERENCE_RANK_FIELDS]
    )
    for ref in refs:
        if ref.taxid in result:
            continue
        for field, fallback_rank in REFERENCE_RANK_FIELDS:
            taxon = getattr(ref, field)
            if taxon is not None:
                result[ref.taxid] = {
                    "taxon_name": taxon.name,
                    "rank": taxon.rank or fallback_rank,
                }
                break

    return result


def _get_taxon(taxid: str) -> Optional[Taxon]:
    """
    intent: Resolve a taxid string to its Taxon object when numerically valid.
    constraints: Returns None for non-numeric or missing taxids.
    side-effects: none (read-only).
    """
    try:
        numeric_taxid = int(str(taxid).strip())
    except (TypeError, ValueError):
        return None
    return Taxon.objects.filter(taxid=numeric_taxid).first()


def get_taxon_descendant_taxids(taxon: Taxon) -> List[int]:
    """
    intent: Identify every taxon strictly beneath a selected Taxon using the Taxon.parent tree.
    constraints: Traverses breadth-first in batched levels; excludes the selected taxon itself; guards against cycles/duplicates.
    side-effects: none (read-only).
    """
    seen_pks = {taxon.pk}
    descendant_taxids = set()
    frontier = [taxon.pk]

    while frontier:
        children = list(
            Taxon.objects.filter(parent_id__in=frontier)
            .values_list("pk", "taxid")
        )
        frontier = []
        for child_pk, child_taxid in children:
            if child_pk in seen_pks:
                continue
            seen_pks.add(child_pk)
            descendant_taxids.add(child_taxid)
            frontier.append(child_pk)

    return sorted(descendant_taxids)


def _relevant_taxon_taxids_for_reports(report_taxids) -> set:
    """
    intent: Collect Taxon.taxid values relevant to the user's current reports (report taxa, their ancestors and ReferenceTaxid lineage taxa).
    constraints: Accepts report taxid strings; ignores non-numeric IDs and missing Taxon rows.
    side-effects: none (read-only).
    """
    numeric_report_taxids = set()
    for report_taxid in report_taxids:
        try:
            numeric_report_taxids.add(int(str(report_taxid).strip()))
        except (TypeError, ValueError):
            pass

    relevant = set()
    if numeric_report_taxids:
        initial_taxa = list(
            Taxon.objects.filter(taxid__in=list(numeric_report_taxids))
            .only("pk", "taxid", "parent_id")
        )
        seen_pks = {taxon.pk for taxon in initial_taxa}
        relevant.update(taxon.taxid for taxon in initial_taxa)
        frontier = {
            taxon.parent_id
            for taxon in initial_taxa
            if taxon.parent_id is not None
        }

        while frontier:
            parents = list(
                Taxon.objects.filter(pk__in=list(frontier))
                .only("pk", "taxid", "parent_id")
            )
            frontier = set()
            for parent in parents:
                if parent.pk in seen_pks:
                    continue
                seen_pks.add(parent.pk)
                relevant.add(parent.taxid)
                if parent.parent_id is not None:
                    frontier.add(parent.parent_id)

    if report_taxids:
        rank_fields = [field for field, _rank in REFERENCE_RANK_FIELDS]
        reference_rows = ReferenceTaxid.objects.filter(
            taxid__in=list(report_taxids)
        ).values(*[f"{field}__taxid" for field in rank_fields])
        for row in reference_rows:
            for field in rank_fields:
                reference_taxid = row.get(f"{field}__taxid")
                if reference_taxid is not None:
                    relevant.add(reference_taxid)

    return relevant


def _lineage_for_taxon(taxon: Taxon, cache: Dict[int, Taxon]) -> str:
    """
    intent: Build a display lineage string by climbing Taxon.parent.
    constraints: Reuses cache by Taxon pk; guards against cycles; returns names from root to taxon.
    side-effects: populates the supplied cache with loaded parent Taxon rows.
    """
    names = []
    seen = set()
    node = taxon
    while node is not None and node.pk not in seen:
        seen.add(node.pk)
        names.append(node.name)
        if not node.parent_id:
            break
        parent = cache.get(node.parent_id)
        if parent is None:
            parent = (
                Taxon.objects.filter(pk=node.parent_id)
                .only("pk", "name", "parent_id")
                .first()
            )
            if parent is not None:
                cache[parent.pk] = parent
        node = parent
    return " > ".join(reversed(names))


def _taxon_info(taxid: str, taxon: Optional[Taxon]) -> Dict[str, Optional[str]]:
    """
    intent: Build the selected taxon header, preferring the Taxon tree lineage.
    constraints: Falls back to ReferenceTaxid lineage/name when Taxon data is unavailable.
    side-effects: none (read-only).
    """
    info = {
        "taxid": taxid,
        "name": taxid,
        "rank": None,
        "lineage": "",
    }

    if taxon is not None:
        info["name"] = taxon.name
        info["rank"] = taxon.rank
        names = []
        seen = set()
        node = taxon
        while node is not None and node.taxid not in seen:
            seen.add(node.taxid)
            names.append(node.name)
            node = Taxon.objects.filter(pk=node.parent_id).first() if node.parent_id else None
        info["lineage"] = " > ".join(reversed(names))
        return info

    taxonomy = _taxonomy_for_taxids([taxid]).get(taxid, {})
    info["name"] = taxonomy.get("taxon_name") or taxid
    info["rank"] = taxonomy.get("rank")

    ref = (
        ReferenceTaxid.objects.filter(taxid=taxid)
        .select_related(*[field for field, _rank in REFERENCE_RANK_FIELDS])
        .first()
    )
    if ref is not None and ref.lineage:
        info["lineage"] = ref.lineage.replace(";", " > ")
    return info


def _matched_reports(
    user,
    taxid: str,
    taxon: Optional[Taxon],
    project_tag_id: Optional[int] = None,
) -> Any:
    """
    intent: Build the queryset of user reports matching a taxid or any Taxon beneath it.
    constraints: Computes the selected Taxon's subtree; matches FinalReport.taxid and ReferenceTaxid lineage rank FKs against that subtree; falls back to exact taxid when Taxon metadata is missing; respects optional ProjectTag scope.
    side-effects: none (read-only queryset construction).
    """
    if taxon is not None:
        subtree_taxids = set(get_taxon_descendant_taxids(taxon))
        subtree_taxids.add(taxon.taxid)
        subtree_taxid_list = sorted(subtree_taxids)
        subtree_taxid_strings = [
            str(taxid_value) for taxid_value in subtree_taxid_list
        ]

        lineage_filter = Q()
        for field, _rank in REFERENCE_RANK_FIELDS:
            lineage_filter |= Q(
                **{f"{field}__taxid__in": subtree_taxid_list}
            )
        reference_taxids = (
            ReferenceTaxid.objects.filter(
                Q(taxid__in=subtree_taxid_strings) | lineage_filter
            )
            .exclude(taxid__isnull=True)
            .exclude(taxid="")
            .values("taxid")
        )
        match_filter = Q(taxid__in=subtree_taxid_strings) | Q(
            taxid__in=reference_taxids
        )
    else:
        match_filter = Q(taxid=taxid)

    return _scoped_reports(user, project_tag_id=project_tag_id).filter(match_filter)


def search_taxa_by_description(
    user,
    query: str,
    limit: int = SEARCH_TAXA_LIMIT,
    project_tag_id: Optional[int] = None,
) -> List[Dict[str, Any]]:
    """
    intent: Return selectable report taxa matching a description substring without calculating dashboard stats.
    constraints: query is trimmed and must be non-empty; scoped to the user's active project samples and optional resolved ProjectTag; returns at most limit distinct taxids.
    side-effects: none (read-only).
    """
    query = (query or "").strip()
    if not query:
        return []

    reports = (
        _scoped_reports(user, project_tag_id=project_tag_id)
        .filter(description__icontains=query)
        .exclude(taxid__isnull=True)
        .exclude(taxid="")
        .exclude(description__isnull=True)
        .exclude(description="")
    )

    taxids = list(
        reports.values_list("taxid", flat=True)
        .distinct()
        .order_by("taxid")[:limit]
    )
    if not taxids:
        return []

    rows = (
        reports.filter(taxid__in=taxids)
        .values("taxid", "description", "accid")
        .order_by("taxid")
        .distinct("taxid")
    )
    row_by_taxid = {row["taxid"]: row for row in rows}
    taxonomy = _taxonomy_for_taxids(taxids)

    matches = []
    for taxid in taxids:
        row = row_by_taxid.get(taxid)
        if row is None:
            continue
        taxon_meta = taxonomy.get(taxid, {})
        matches.append(
            {
                "taxid": taxid,
                "description": row["description"] or "",
                "accid": row["accid"] or "",
                "taxon_name": taxon_meta.get("taxon_name"),
                "rank": taxon_meta.get("rank"),
            }
        )
    return matches


def search_taxa_by_taxon_name(
    user,
    query: str,
    limit: int = SEARCH_TAXA_LIMIT,
    project_tag_id: Optional[int] = None,
) -> List[Dict[str, Any]]:
    """
    intent: Return selectable taxa whose Taxon.name matches a query, restricted to taxa relevant to the user's scoped reports.
    constraints: query is trimmed and must be non-empty; candidates must be report taxa or ancestors/lineage taxa present in the scoped reports; returns at most limit taxa; does not calculate dashboard stats.
    side-effects: none (read-only).
    """
    query = (query or "").strip()
    if not query:
        return []

    scoped_reports = _scoped_reports(user, project_tag_id=project_tag_id)
    report_taxids = set(
        scoped_reports.exclude(taxid__isnull=True)
        .exclude(taxid="")
        .values_list("taxid", flat=True)
        .distinct()
    )
    if not report_taxids:
        return []

    relevant_taxids = _relevant_taxon_taxids_for_reports(report_taxids)
    if not relevant_taxids:
        return []

    taxa = list(
        Taxon.objects.filter(
            taxid__in=list(relevant_taxids),
            name__icontains=query,
        ).order_by("name")[:limit]
    )
    if not taxa:
        return []

    lineage_cache: Dict[int, Taxon] = {}
    return [
        {
            "taxid": str(taxon.taxid),
            "description": taxon.name or "",
            "accid": "",
            "taxon_name": taxon.name or "",
            "rank": taxon.rank,
            "lineage": _lineage_for_taxon(taxon, lineage_cache),
        }
        for taxon in taxa
    ]


def _run_label(run: Any) -> Optional[str]:
    """
    intent: Return a readable workflow label for a RunMain.
    constraints: Falls back to run.name then run id if parameter/leaf metadata is missing.
    side-effects: none (read-only; may perform lazy relation lookup if not select_related).
    """
    if run is None:
        return None
    try:
        parameter_set = run.parameter_set
        leaf = parameter_set.leaf if parameter_set is not None else None
        if leaf is not None:
            return f"run {leaf.id_str}"
    except Exception:
        pass
    return run.name or f"run {run.pk}"


def _run_payload(run: Any, project, sample) -> Dict[str, Any]:
    """
    intent: Serialize workflow identity, link and last_modified timestamp for a report row.
    constraints: run may be None; link requires a non-null run and project/sample ids.
    side-effects: none (read-only).
    """
    if run is None:
        return {
            "run_id": None,
            "run_name": None,
            "run_type": None,
            "run_url": None,
            "last_modified": None,
        }
    return {
        "run_id": run.pk,
        "run_name": _run_label(run),
        "run_type": run.run_type,
        "run_url": reverse(
            "sample_detail", args=[project.pk, sample.pk, run.pk]
        ),
        "last_modified": _iso_datetime(run.last_modified),
    }


def _report_metrics(report: FinalReport) -> Dict[str, Any]:
    """
    intent: Serialize the mapping statistics and flags of one FinalReport.
    constraints: Missing nullable metrics remain None; control flag label comes from FinalReport options without extra queries.
    side-effects: none (pure).
    """
    return {
        "report_id": report.pk,
        "taxid": report.taxid,
        "accid": report.accid,
        "description": report.description,
        "coverage": report.coverage,
        "depth": report.depth,
        "depthR": report.depthR,
        "mapped_reads": report.mapped_reads,
        "ref_proportion": report.ref_proportion,
        "mapped_proportion": report.mapped_proportion,
        "windows_covered": report.windows_covered,
        "windows_covered_percent": _windows_covered_percent(report.windows_covered),
        "mapping_success": report.mapping_success,
        "control_flag": report.control_flag,
        "control_flag_str": FinalReport.control_flag_options.get(
            report.control_flag, ""
        ),
    }


def _sample_links(project, sample) -> Dict[str, str]:
    """
    intent: Build navigation links for a project/sample row.
    constraints: Requires persisted project and sample pk values.
    side-effects: none (pure URL reverse).
    """
    return {
        "project_url": reverse("PIproject_samples", args=[project.pk]),
        "sample_url": reverse("sample_main", args=[project.pk, sample.pk]),
        "compound_report_url": reverse(
            "televir_sample_compound_report", args=[project.pk, sample.pk]
        ),
    }


def _sample_name(sample) -> str:
    """
    intent: Choose the display name for a PIProject_Sample.
    constraints: Prefers PIProject_Sample.name, then underlying Sample.name, then the pk.
    side-effects: none (read-only).
    """
    if sample.name:
        return sample.name
    try:
        underlying_name = sample.sample.name
        if underlying_name:
            return underlying_name
    except Exception:
        pass
    return f"Sample {sample.pk}"


def _best_report_key(report: FinalReport) -> Tuple[float, float, float, float, int]:
    """
    intent: Rank reports to select the best report for a sample.
    constraints: Missing metrics sort below numeric values; report pk breaks ties.
    side-effects: none (pure).
    """
    return (
        report.coverage if report.coverage is not None else float("-inf"),
        report.mapped_reads if report.mapped_reads is not None else float("-inf"),
        report.mapped_proportion
        if report.mapped_proportion is not None
        else float("-inf"),
        report.ref_proportion if report.ref_proportion is not None else float("-inf"),
        report.pk or 0,
    )


def _bucket_stats_payload(bucket: _AggregateBucket) -> Dict[str, Any]:
    """
    intent: Convert a bucket's accumulators into JSON-friendly aggregate fields.
    constraints: Missing metrics are returned as None; totals are 0 when no numeric values exist.
    side-effects: none (pure).
    """
    windows_max = bucket.windows_covered.max
    return {
        "reports_count": bucket.reports,
        "workflow_count": len(bucket.runs),
        "mapped_reads_total": _total_int(bucket.mapped_reads),
        "mapped_reads_max": _round(bucket.mapped_reads.max, 0),
        "coverage_max": _round(bucket.coverage.max),
        "coverage_mean": _round(bucket.coverage.mean),
        "ref_proportion_max": _round(bucket.ref_proportion.max),
        "ref_proportion_mean": _round(bucket.ref_proportion.mean),
        "mapped_proportion_max": _round(bucket.mapped_proportion.max),
        "mapped_proportion_mean": _round(bucket.mapped_proportion.mean),
        "windows_covered_max": _round(windows_max),
        "windows_covered_percent_max": _round(
            windows_max * 100 if windows_max is not None else None, 1
        ),
        "control_flagged_reports": bucket.control_reports,
    }


def build_taxon_dashboard(
    user,
    taxid: str,
    project_tag_id: Optional[int] = None,
) -> Dict[str, Any]:
    """
    intent: Calculate the selected taxon's per-user project, sample and historical-hit dashboard.
    constraints: taxid must be non-empty; scoped to the user's active project samples and optional resolved ProjectTag; timeline groups one point per distinct non-null RunMain.last_modified timestamp.
    side-effects: none (read-only).
    """
    taxid = str(taxid or "").strip()
    taxon = _get_taxon(taxid)
    taxon_payload = _taxon_info(taxid, taxon)

    reports = (
        _matched_reports(user, taxid, taxon, project_tag_id=project_tag_id)
        .select_related(
            "run",
            "run__parameter_set__leaf__software_tree",
            "sample",
            "sample__project",
            "sample__sample",
        )
        .order_by("id")
    )

    overall = _AggregateBucket()
    project_buckets: Dict[int, _AggregateBucket] = defaultdict(_AggregateBucket)
    project_objects: Dict[int, Any] = {}
    sample_rows: Dict[int, Dict[str, Any]] = {}
    timeline_hits: List[Dict[str, Any]] = []
    timeline_events: Dict[Any, Dict[str, Any]] = {}

    for report in reports:
        sample = report.sample
        project = sample.project
        project_id = project.pk

        overall.add_report(report)
        project_buckets[project_id].add_report(report)
        project_objects[project_id] = project
        sample_name = _sample_name(sample)
        links = _sample_links(project, sample)

        sample_row = sample_rows.get(sample.pk)
        if sample_row is None:
            sample_row = {
                "sample": sample,
                "project": project,
                "sample_name": sample_name,
                "reports_count": 0,
                "run_ids": set(),
                "best_report": None,
                "best_report_key": None,
            }
            sample_rows[sample.pk] = sample_row
        sample_row["reports_count"] += 1
        if report.run_id is not None:
            sample_row["run_ids"].add(report.run_id)
        report_key = _best_report_key(report)
        if (
            sample_row["best_report_key"] is None
            or report_key > sample_row["best_report_key"]
        ):
            sample_row["best_report"] = report
            sample_row["best_report_key"] = report_key

        hit = {
            "project_id": project_id,
            "project_name": project.name,
            "project_url": links["project_url"],
            "sample_id": sample.pk,
            "sample_name": sample_name,
            "sample_is_control": sample.is_control,
            "compound_report_url": links["compound_report_url"],
            "sample_url": links["sample_url"],
        }
        hit.update(_run_payload(report.run, project, sample))
        hit.update(_report_metrics(report))
        timeline_hits.append(hit)

        run = report.run
        if run is not None and run.last_modified is not None:
            timestamp = run.last_modified
            event = timeline_events.get(timestamp)
            if event is None:
                event = {
                    "last_modified": timestamp,
                    "hits": 0,
                    "samples": set(),
                    "projects": set(),
                    "mapped_reads": _Stats(),
                    "coverage": _Stats(),
                    "ref_proportion": _Stats(),
                }
                timeline_events[timestamp] = event
            event["hits"] += 1
            event["samples"].add(sample.pk)
            event["projects"].add(project_id)
            event["mapped_reads"].add(report.mapped_reads)
            event["coverage"].add(report.coverage)
            event["ref_proportion"].add(report.ref_proportion)

    project_ids = list(project_objects.keys())
    total_samples_by_project: Dict[int, int] = {}
    if project_ids:
        total_samples_by_project = {
            row["project_id"]: row["total"]
            for row in (
                PIProject_Sample.objects.filter(
                    project_id__in=project_ids, is_deleted=False
                )
                .values("project_id")
                .annotate(total=Count("id"))
            )
        }

    project_rows = []
    for project_id, bucket in project_buckets.items():
        project = project_objects[project_id]
        project_rows.append(
            {
                "project_id": project_id,
                "project_name": project.name,
                "project_url": reverse("PIproject_samples", args=[project_id]),
                "samples_with_taxon": len(bucket.samples),
                "samples_total": total_samples_by_project.get(project_id, 0),
                **_bucket_stats_payload(bucket),
            }
        )
    project_rows.sort(key=lambda row: ((row["project_name"] or "").lower(), row["project_id"]))

    serialized_samples = []
    for sample_row in sample_rows.values():
        sample = sample_row["sample"]
        project = sample_row["project"]
        links = _sample_links(project, sample)
        best_report = sample_row["best_report"]
        best_payload = {}
        if best_report is not None:
            best_payload = _run_payload(best_report.run, project, sample)
            best_payload.update(_report_metrics(best_report))
        serialized_samples.append(
            {
                "sample_id": sample.pk,
                "sample_name": sample_row["sample_name"],
                "sample_is_control": sample.is_control,
                "project_id": project.pk,
                "project_name": project.name,
                "reports_count": sample_row["reports_count"],
                "workflow_count": len(sample_row["run_ids"]),
                "best_report": best_payload,
                **links,
            }
        )
    serialized_samples.sort(
        key=lambda row: (
            (row["project_name"] or "").lower(),
            (row["sample_name"] or "").lower(),
            row["sample_id"],
        )
    )

    timeline_event_rows = []
    for timestamp, event in timeline_events.items():
        timeline_event_rows.append(
            (
                _iso_datetime(timestamp),
                {
                    "last_modified": _iso_datetime(timestamp),
                    "hits": event["hits"],
                    "samples": len(event["samples"]),
                    "projects": len(event["projects"]),
                    "mapped_reads": _total_int(event["mapped_reads"]),
                    "max_coverage": _round(event["coverage"].max),
                    "ref_proportion_max": _round(event["ref_proportion"].max),
                    "ref_proportion_mean": _round(event["ref_proportion"].mean),
                },
            )
        )
    timeline_event_rows.sort(key=lambda item: item[0] or "")
    serialized_events = [item[1] for item in timeline_event_rows]

    timeline_hits.sort(
        key=lambda hit: (
            hit["last_modified"] is not None,
            hit["last_modified"] or "",
        ),
        reverse=True,
    )

    summary = {
        "projects_count": len(project_rows),
        "samples_count": len(serialized_samples),
        **_bucket_stats_payload(overall),
        "control_samples": len(overall.control_samples),
    }

    return {
        "taxon": taxon_payload,
        "summary": summary,
        "projects": project_rows,
        "samples": serialized_samples,
        "timeline": {
            "events": serialized_events,
            "hits": timeline_hits,
        },
    }
