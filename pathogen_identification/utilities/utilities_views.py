import json
import logging
import os
from typing import Dict, List, Optional, Union

import pandas as pd
from django.db import IntegrityError, transaction
from django.db.models import Q
from django.db.models.query import QuerySet
from django.urls import reverse
from django.utils.safestring import mark_safe

from constants.constants import Constants
from fluwebvirus.settings import (BASE_DIR, MEDIA_ROOT, MEDIA_URL, STATIC_ROOT,
                                  STATIC_URL, STATICFILES_DIRS)
from managing_files.models import Sample as INSaFLU_Sample
from pathogen_identification.constants_settings import \
    ConstantsSettings as PIConstantsSettings
from pathogen_identification.models import (ContigClassification, FinalReport,
                                            GroupReportData, ParameterSet,
                                            PIProject_Sample, Projects,
                                            RawReference,
                                            RawReferenceCompoundModel,
                                            ReadClassification,
                                            ReferenceMap_Main, ReferencePanel,
                                            ReferenceSourceFileMap,
                                            ReferenceTaxid, ReportAggregate,
                                            ReportGroup, RunAssembly,
                                            RunDetail, RunMain,
                                            RunReadsRegister, SoftwareTree,
                                            SoftwareTreeNode, TelevirRunQC)
from pathogen_identification.utilities.clade_objects import Clade
from pathogen_identification.utilities.overlap_manager import \
    ReadOverlapManager
from pathogen_identification.utilities.televir_parameters import (
    LayoutParams, TelevirParameters)
from pathogen_identification.utilities.utilities_general import (
    infer_run_media_dir, merge_classes, simplify_name)
from pathogen_identification.utilities.utilities_pipeline import Utils_Manager
from settings.constants_settings import ConstantsSettings
from settings.models import Parameter, Software


def remove_pre_static(path: Optional[str]) -> str:
    if not path:
        return ""
    cwd = os.getcwd()
    if path.startswith(cwd):
        path = path[len(cwd) :]

    path = path.replace(STATIC_ROOT, STATIC_URL)
    path = path.replace(MEDIA_ROOT, MEDIA_URL)
    # path = mark_safe(path)
    return path


class QCSoftware:
    """
    Class to manage QC software
    """

    def __init__(self, software: str, parameters: str):
        self.software = software
        self._parameters = parameters

    @property
    def parameters(self):
        """
        get parameters, remove any paths to keep only basename
        """
        if self._parameters is None:
            return None

        # remove pwd
        if not "/" in self._parameters:
            return self._parameters
        parameters = self._parameters.split(" ")
        for i, param in enumerate(parameters):
            if "/" in param:
                parameters[i] = os.path.basename(param)
        parameters = " ".join(parameters)

        return parameters

    def __str__(self):
        return f"QCSoftware(software={self.software}, parameters={self.parameters})"

    def __eq__(self, other):
        if not isinstance(other, QCSoftware):
            return False
        return self.software == other.software and self.parameters == other.parameters

    def __hash__(self):
        return hash((self.software, self.parameters))


class MultipleQCSoftware:
    """
    Class to manage multiple QC software
    """

    def __init__(self, software: List[QCSoftware]):
        self.software = software

    def add_software(self, software: QCSoftware):
        """
        Add software to the list
        """
        if software not in self.software:
            self.software.append(software)

    def __str__(self):
        return f"MultipleQCSoftware(software={self.software})"

    def __eq__(self, other):
        if not isinstance(other, MultipleQCSoftware):
            return False
        return set(self.software) == set(other.software)

    def __hash__(self):
        return hash(frozenset(self.software))

    def __len__(self):
        return len(self.software)

    def __getitem__(self, index):
        if index >= len(self.software):
            raise IndexError("Index out of range")
        return self.software[index]


class ProcessedSample:
    """
    Class to process sample
    """

    def __init__(self, sample: PIProject_Sample):
        self.sample = sample
        self.process_type = None
        self.qc = False
        self.host_depletion = False
        self.enrichment = False
        self.software_qc: Optional[MultipleQCSoftware] = None
        self.software_enrichment = None
        self.software_host_depletion = None
        self._parameters_enrichment = None
        self._parameters_host_depletion = None

        self.processed_path_r1 = None
        self.processed_path_r2 = None

    def __str__(self):
        return f"ProcessedSample(sample={self.sample}, qc={self.qc}, host_depletion={self.host_depletion}, enrichment={self.enrichment})"

    def _identity(self):
        return (
            self.sample.pk if self.sample is not None else None,
            self.process_type,
            self.software_qc,
            self.software_enrichment,
            self.software_host_depletion,
            self.parameters_enrichment,
            self.parameters_host_depletion,
        )

    def __eq__(self, other):
        if not isinstance(other, ProcessedSample):
            return NotImplemented
        return self._identity() == other._identity()

    def __hash__(self):
        return hash(self._identity())

    @property
    def parameters_enrichment(self):
        """
        get parameters, remove any paths to keep only basename
        """
        if self._parameters_enrichment is None:
            return None

        # remove pwd
        if not "/" in self._parameters_enrichment:
            return self._parameters_enrichment
        parameters = self._parameters_enrichment.split(" ")
        for i, param in enumerate(parameters):
            if "/" in param:
                parameters[i] = os.path.basename(param)
        parameters = " ".join(parameters)

        return parameters

    @property
    def parameters_host_depletion(self):
        """
        get parameters, remove any paths to keep only basename
        """
        if self._parameters_host_depletion is None:
            return None

        # remove pwd
        if not "/" in self._parameters_host_depletion:
            return self._parameters_host_depletion
        parameters = self._parameters_host_depletion.split(" ")
        for i, param in enumerate(parameters):
            if "/" in param:
                parameters[i] = os.path.basename(param)
        parameters = " ".join(parameters)

        return parameters

    @property
    def processed_r1_download(self):
        """
        return processed r1 download
        """
        if self.processed_path_r1 is None:
            return None

        # remove pwd
        processed_path_r1_download = self.processed_path_r1.split("media/")[-1]

        processed_path_r1_download = os.path.join(
            MEDIA_URL,
            processed_path_r1_download,
        )

        return processed_path_r1_download

    @property
    def processed_r2_download(self):
        """
        return processed r2 download
        """
        if self.processed_path_r2 is None:
            return "None"

        # remove pwd
        processed_path_r2_download = self.processed_path_r2.split("media/")[-1]

        processed_path_r2_download = os.path.join(
            MEDIA_URL,
            processed_path_r2_download,
        )

        return processed_path_r2_download


class SampleReadsRetrieve:

    def __init__(self, sample: INSaFLU_Sample):
        self.sample = sample
        self.utils = Utils_Manager()

    @staticmethod
    def _safe_exists(path) -> bool:
        """os.path.exists that tolerates NULL/None path fields."""
        return bool(path) and os.path.exists(path)

    @staticmethod
    def _add_qc_software(psample: ProcessedSample, params_df, module_name: str):
        """Add the QC software(s) of a module to the sample, merging with any existing."""
        qc_block = params_df.loc[params_df.index == module_name]
        if psample.software_qc is None:
            psample.software_qc = MultipleQCSoftware([])
        for row in qc_block.iterrows():
            software_qc = QCSoftware(row[1]["software_name"], row[1]["value"])
            psample.software_qc.add_software(software_qc)
        psample.qc = True

    def register_processed_reads(
        self, register: RunReadsRegister, params_df=None
    ) -> Optional[ProcessedSample]:
        """
        get processed reads from a single run reads register
        """
        if (
            register is None
            or register.run is None
            or register.run.parameter_set is None
        ):
            return None


        if params_df is None:
            params_df = self.utils.get_leaf_parameters(
                register.run.parameter_set.leaf
            )
            params_df.set_index("module", inplace=True)
            psample = ProcessedSample(
                sample=register.run.parameter_set.sample,
            )

        if ConstantsSettings.PIPELINE_NAME_host_depletion in params_df.index:

            if self._safe_exists(register.depleted_reads_r1) is False:
                return None

            host_depletion_software = params_df.loc[
                ConstantsSettings.PIPELINE_NAME_host_depletion, "software_name"
            ]

            host_depletion_parameters = params_df.loc[
                ConstantsSettings.PIPELINE_NAME_host_depletion, "value"
            ]

            psample = ProcessedSample(
                sample=register.run.parameter_set.sample,
            )

            psample.host_depletion = True
            psample.process_type = ConstantsSettings.PIPELINE_NAME_host_depletion
            psample.software_host_depletion = host_depletion_software
            psample._parameters_host_depletion = host_depletion_parameters
            psample.processed_path_r1 = register.depleted_reads_r1

            if ConstantsSettings.PIPELINE_NAME_viral_enrichment in params_df.index:

                enrichment_software = params_df.loc[
                    ConstantsSettings.PIPELINE_NAME_viral_enrichment, "software_name"
                ]
                enrichment_parameters = params_df.loc[
                    ConstantsSettings.PIPELINE_NAME_viral_enrichment, "value"
                ]

                psample.enrichment = True
                psample.process_type = f"{ConstantsSettings.PIPELINE_NAME_viral_enrichment} + {psample.process_type}"
                psample.software_enrichment = enrichment_software
                psample._parameters_enrichment = enrichment_parameters

            if ConstantsSettings.PIPELINE_NAME_extra_qc in params_df.index:
                psample.process_type = f"{ConstantsSettings.PIPELINE_NAME_extra_qc} + {psample.process_type}"
                self._add_qc_software(
                    psample,
                    params_df,
                    ConstantsSettings.PIPELINE_NAME_extra_qc,
                )

            if ConstantsSettings.PIPELINE_NAME_validation_qc in params_df.index:
                psample.process_type = f"{ConstantsSettings.PIPELINE_NAME_validation_qc} + {psample.process_type}"
                self._add_qc_software(
                    psample,
                    params_df,
                    ConstantsSettings.PIPELINE_NAME_validation_qc,
                )

            if self._safe_exists(register.depleted_reads_r2):
                psample.processed_path_r2 = register.depleted_reads_r2

            return psample

        elif ConstantsSettings.PIPELINE_NAME_viral_enrichment in params_df.index:
            print(f"Processing viral enrichment for run {register.pk}")
            print(register.enriched_reads_r1 )
            if self._safe_exists(register.enriched_reads_r1) is False:
                return None

            enrichment_software = params_df.loc[
                ConstantsSettings.PIPELINE_NAME_viral_enrichment, "software_name"
            ]
            enrichment_parameters = params_df.loc[
                ConstantsSettings.PIPELINE_NAME_viral_enrichment, "value"
            ]

            psample = ProcessedSample(
                sample=register.run.parameter_set.sample,
            )

            psample.enrichment = True
            psample.process_type = ConstantsSettings.PIPELINE_NAME_viral_enrichment
            psample.software_enrichment = enrichment_software
            psample._parameters_enrichment = enrichment_parameters

            if ConstantsSettings.PIPELINE_NAME_extra_qc in params_df.index:
                psample.process_type = f"{ConstantsSettings.PIPELINE_NAME_extra_qc} + {psample.process_type}"
                self._add_qc_software(
                    psample,
                    params_df,
                    ConstantsSettings.PIPELINE_NAME_extra_qc,
                )

            if ConstantsSettings.PIPELINE_NAME_validation_qc in params_df.index:
                psample.process_type = f"{ConstantsSettings.PIPELINE_NAME_validation_qc} + {psample.process_type}"
                self._add_qc_software(
                    psample,
                    params_df,
                    ConstantsSettings.PIPELINE_NAME_validation_qc,
                )

            psample.processed_path_r1 = register.enriched_reads_r1
            if self._safe_exists(register.enriched_reads_r2):
                psample.processed_path_r2 = register.enriched_reads_r2
            return psample

        elif ConstantsSettings.PIPELINE_NAME_extra_qc in params_df.index:
            if self._safe_exists(register.qc_reads_r1) is False:
                return None

            psample = ProcessedSample(
                sample=register.run.parameter_set.sample,
            )

            psample.process_type = ConstantsSettings.PIPELINE_NAME_extra_qc
            self._add_qc_software(
                psample,
                params_df,
                ConstantsSettings.PIPELINE_NAME_extra_qc,
            )

            if ConstantsSettings.PIPELINE_NAME_validation_qc in params_df.index:
                psample.process_type = f"{ConstantsSettings.PIPELINE_NAME_validation_qc} + {psample.process_type}"
                self._add_qc_software(
                    psample,
                    params_df,
                    ConstantsSettings.PIPELINE_NAME_validation_qc,
                )

            psample.processed_path_r1 = register.qc_reads_r1
            if self._safe_exists(register.qc_reads_r2):
                psample.processed_path_r2 = register.qc_reads_r2
            return psample


        elif ConstantsSettings.PIPELINE_NAME_validation_qc in params_df.index:
            if self._safe_exists(register.qc_reads_r1) is False:
                return None

            psample = ProcessedSample(
                sample=register.run.parameter_set.sample,
            )

            psample.process_type = ConstantsSettings.PIPELINE_NAME_validation_qc
            self._add_qc_software(
                psample,
                params_df,
                ConstantsSettings.PIPELINE_NAME_validation_qc,
            )

            psample.processed_path_r1 = register.qc_reads_r1
            if self._safe_exists(register.qc_reads_r2):
                psample.processed_path_r2 = register.qc_reads_r2
            return psample

        return None

    def parameter_set_processed_reads(
        self, parameter_set: ParameterSet
    ) -> List[ProcessedSample]:
        """
        get processed reads from parameter set
        """
        params_df = self.utils.get_leaf_parameters(parameter_set.leaf)
        params_df.set_index("module", inplace=True)

        registered_runs = RunReadsRegister.objects.filter(
            run__parameter_set=parameter_set,
        )

        if registered_runs.count() == 0:
            return []

        processed_samples = [
            self.register_processed_reads(register, params_df)
            for register in registered_runs
        ]

        # get unique processed samples
        return list(
            set(psample for psample in processed_samples if psample is not None)
        )

    @property
    def processed_reads(self) -> List[ProcessedSample]:
        """
        get processed reads
        """

        # get parameter sets
        parameter_sets = ParameterSet.objects.filter(
            sample__sample=self.sample,
            status=ParameterSet.STATUS_FINISHED,
        ).distinct("leaf__tree_index")

        if parameter_sets.count() == 0:
            return []

        processed_samples: List[ProcessedSample] = []

        for parameter_set in parameter_sets:
            processed_samples += self.parameter_set_processed_reads(parameter_set)

        # get unique processed samples
        processed_samples = list(set(processed_samples))

        return processed_samples


def parse_windows_covered(window_value):
    """
    Parse a 'covered/total' windows string into (covered, total, fraction).
    Returns None when the value is missing, 'NA' or malformed.
    """
    if not window_value or "/" not in str(window_value):
        return None

    try:
        covered, total = str(window_value).split("/")
        covered, total = int(covered), int(total)
    except (TypeError, ValueError):
        return None

    if total <= 0:
        return None

    return covered, total, covered / total


def windows_percent_class(percent):
    if percent is None:
        return ""
    if percent >= 66:
        return "bg-success"
    if percent >= 33:
        return "bg-warning"
    return "bg-danger"


def summarize_reports(reports):
    """
    Summarize a list of report wrappers for a species/group header.

    - windows covered: best fraction across reports
    - mapping presence: whether reads and/or contigs were mapped
    - workflows: distinct workflow leaves the reports were found in
    """
    best = None
    had_reads = False
    had_contigs = False
    workflow_ids = set()

    for report in reports:
        parsed = parse_windows_covered(getattr(report, "windows_covered", None))
        if parsed is not None and (best is None or parsed[2] > best[2]):
            best = parsed

        success = getattr(report, "mapping_success", None)
        if success in ("reads", "reads and contigs"):
            had_reads = True
        if success in ("contigs", "reads and contigs"):
            had_contigs = True

        for run in getattr(report, "found_in_runs", []) or []:
            leaf = None
            parameter_set = getattr(run, "parameter_set", None)
            if parameter_set is not None:
                leaf = getattr(parameter_set, "leaf", None)
            workflow_ids.add(leaf.pk if leaf is not None else getattr(run, "pk", None))

    workflow_ids.discard(None)

    percent = round(best[2] * 100, 1) if best is not None else None

    return {
        "windows_covered": f"{best[0]}/{best[1]}" if best is not None else None,
        "windows_covered_percent": percent,
        "windows_covered_class": windows_percent_class(percent),
        "mapped_reads": had_reads,
        "mapped_contigs": had_contigs,
        "workflow_count": len(workflow_ids),
    }


class SampleReferenceManager:
    
    def __init__(self, sample: PIProject_Sample):
        self.sample = sample
        self.software_tree: SoftwareTree = self.proxy_tree_prepare()
        self.software_tree_node_storage: Optional[SoftwareTreeNode] = (
            self.proxy_leaf_prepare()
        )
        self.prep_storage()


    @staticmethod
    def aggregate_report_taxa(sample) -> list:
        latest_report_aggregate = ReportAggregate.objects.filter(
            sample=sample, run=None
        ).order_by("-date_created").first()

        if latest_report_aggregate is None:
            latest_report_aggregate = ReportAggregateEmpty()    
            report_groups = ReportGroup.objects.none()
        else:
            report_groups = ReportGroup.objects.filter(
                aggregator=latest_report_aggregate
            )

        sorted_reports = {
            report_group: ReportList(list(report_group.reports.all())).fetch_report_data(report_group).sort_group_by_private_reads()
            for report_group in report_groups
        }

        reported_taxa = {
            report_group: report_group.main_species for report_group in report_groups
        }

        # group reports by main species and sort by private reads availability
        report_taxa = {
            species: {
                "species": species,
                "report_groups": {
                    rg: sorted_reports[rg] for rg in report_groups if rg.main_species == species
                },
                "total_private_counts": sum(
                    rg.private_counts_safe for rg in report_groups if rg.main_species == species
                )
            }
            for species in set(reported_taxa.values()) if species is not None
        }
    
        if latest_report_aggregate.overlap_heatmap_path is not None:
            group_map = {}

            for taxon_report in report_taxa.values():
                for gp in taxon_report["report_groups"].keys():
                    group_map[gp.name] = taxon_report['species']
                taxon_report['taxon_heatmap_json'] = []
            
            if latest_report_aggregate.overlap_heatmap_json is not None:
                for cell in latest_report_aggregate.overlap_heatmap_json:
                    if group_map.get(cell['x']) == group_map.get(cell['y']):
                        taxon = group_map.get(cell['x'])
                        if taxon is None:
                            continue
                        report_taxa[taxon]['taxon_heatmap_json'].append(cell)
            
            for taxon_report in report_taxa.values():
                if len(taxon_report['taxon_heatmap_json']) == 0 or len(taxon_report['report_groups']) == 1:
                    taxon_report['taxon_heatmap_json'] = None
                else:
                    taxon_report['taxon_heatmap_json'] = json.dumps(taxon_report['taxon_heatmap_json'])

        report_taxa = list(report_taxa.values())
        for taxon_report in report_taxa:
            taxon_report['any_in_control'] = any(
                report.control_flag == FinalReport.CONTROL_FLAG_PRESENT for report_list in taxon_report['report_groups'].values() for report in report_list
            )

        if any(species is None for species in reported_taxa.values()):
            unassigned = {
                "species": {"name": "Unassigned", "taxid": None},
                "report_groups": {
                    rg: sorted_reports[rg] for rg in report_groups if rg.main_species is None
                },
                "total_private_counts": sum(
                    rg.private_counts_safe for rg in report_groups if rg.main_species is None
                ),
                "any_in_control": False
            }
            unassigned["any_in_control"] = all(
                report.control_flag == FinalReport.CONTROL_FLAG_PRESENT for report_list in unassigned['report_groups'].values() for report in report_list
            )
            report_taxa.append(unassigned)

        overall_total_private = sum(
            taxon_report["total_private_counts"] for taxon_report in report_taxa
        )

        for taxon_report in report_taxa:
            reports = [
                report
                for report_list in taxon_report["report_groups"].values()
                for report in report_list
            ]
            taxon_report.update(summarize_reports(reports))
            taxon_report["total_private_percent"] = (
                round(
                    100 * taxon_report["total_private_counts"] / overall_total_private,
                    1,
                )
                if overall_total_private
                else 0
            )
        
        report_taxa = sorted(report_taxa, key=lambda x: len(x["report_groups"]), reverse=True)
        report_taxa = sorted(report_taxa, key=lambda x: x["total_private_counts"], reverse=True)


        return report_taxa
    
    def report_taxa_to_table(self, report_taxa: list) -> list:
        table_data = []
        for taxon_report in report_taxa:
            species = taxon_report["species"]
            report_groups = taxon_report["report_groups"]
            total_private_counts = taxon_report["total_private_counts"]
            any_in_control = taxon_report["any_in_control"]

            for report_group, report_list in report_groups.items():
                report = report_list[0]  # Assuming you want to take the first report in the list
                table_data.append({
                    "sample": self.sample.name,
                    "species": species.name if species else "Unassigned",
                    "report_group": report_group.name,
                    "total_counts": report_group.total_counts,
                    "private_counts": report_group.private_counts,
                    "description": report.description,
                    "accid": report.accid,
                    "taxid": report.taxid,
                })
        
        table_data = sorted(table_data, key=lambda x: (x["species"] if x["species"] else "Unassigned", x["report_group"], x["private_counts"]), reverse=True)
        
        return table_data
    
    def add_reference(self, reference: ReferenceSourceFileMap):
        ref_description = reference.description

        if ref_description is None:
            ref_description = reference.accid

        if len(ref_description) > 150:
            ref_description = ref_description[:150]

        new_reference = RawReference(
            run=self.storage_run,
            accid=reference.accid,
            taxid=reference.taxid,
            description=ref_description,
            status=RawReference.STATUS_UNMAPPED,
            counts=0,
            classification_source="none",
        )

        new_reference.save()

    def proxy_tree_prepare(self):
        try:
            software_tree = SoftwareTree.objects.get(
                version=0,
                technology=self.sample.project.technology,
                owner=self.sample.project.owner,
                project=self.sample.project,
                pipeline_type=SoftwareTree.PIPELINE_TYPE_NONE,
            )
        except SoftwareTree.DoesNotExist:
            software_tree = SoftwareTree.objects.create(
                version=0,
                technology=self.sample.project.technology,
                owner=self.sample.project.owner,
                project=self.sample.project,
                pipeline_type=SoftwareTree.PIPELINE_TYPE_NONE,
            )
            software_tree.save()

        return software_tree

    def copy_panel(self, panel: ReferencePanel) -> ReferencePanel:
        """
        copy panel
        """
        with transaction.atomic():
            original_pk = panel.pk
            panel.pk = None
            panel.panel_type = ReferencePanel.PANEL_TYPE_COPIED
            panel.save()
            try:
                panel.parent = ReferencePanel.objects.get(pk=original_pk)
                panel.save()

            except ReferencePanel.DoesNotExist:
                pass

        return panel

    def proxy_leaf_prepare(self):
        try:
            software_tree_node = SoftwareTreeNode.objects.get(
                software_tree=self.software_tree,
                name="storage",
            )

        except SoftwareTreeNode.DoesNotExist:
            software_tree_node = SoftwareTreeNode.objects.create(
                tree_index=-1,
                software_tree=self.software_tree,
                name="storage",
                parent=None,
            )
            software_tree_node.save()

        except Exception as e:
            print(e)
            software_tree_node = None

        return software_tree_node

    def proxy_parameter_set_prepare(self):
        try:
            parameter_set_management = ParameterSet.objects.get(
                sample__project=self.sample.project,
                sample=self.sample,
                leaf=self.software_tree_node_storage,
                status=ParameterSet.STATUS_PROXIED,
            )

        except ParameterSet.DoesNotExist:
            parameter_set_management = ParameterSet.objects.create(
                sample=self.sample,
                leaf=self.software_tree_node_storage,
                status=ParameterSet.STATUS_PROXIED,
                project=self.sample.project,
            )
            parameter_set_management.save()

        except ParameterSet.MultipleObjectsReturned:
            parameter_set_management = ParameterSet.objects.filter(
                sample__project=self.sample.project,
                sample=self.sample,
                leaf=self.software_tree_node_storage,
                status=ParameterSet.STATUS_PROXIED,
            ).first()

    @property
    def parameter_set_storage(self):
        return ParameterSet.objects.get(
            sample__project=self.sample.project,
            sample=self.sample,
            leaf=self.software_tree_node_storage,
            status=ParameterSet.STATUS_PROXIED,
        )

    def prep_storage(self):
        self.proxy_parameter_set_prepare()

        try:
            storage_run = RunMain.objects.get(
                name="storage",
                run_type=RunMain.RUN_TYPE_STORAGE,
                project=self.sample.project,
                sample=self.sample,
            )
        except RunMain.DoesNotExist:
            storage_run = RunMain.objects.create(
                name="storage",
                sample=self.sample,
                run_type=RunMain.RUN_TYPE_STORAGE,
                project=self.sample.project,
                parameter_set=self.parameter_set_storage,
                host_depletion_performed=False,
                enrichment_performed=False,
            )
            storage_run.save()

    @property
    def storage_run(self):
        return RunMain.objects.get(
            name="storage",
            run_type=RunMain.RUN_TYPE_STORAGE,
            project=self.sample.project,
            sample=self.sample,
        )

    def anchor_parameter_set_leaf(self, leaf: SoftwareTreeNode):
        """
        mapping run from leaf
        """
        try:
            with transaction.atomic():

                parameter_set = ParameterSet.objects.get(
                    sample=self.sample,
                    leaf=leaf,
                    project=self.sample.project,
                )

                if parameter_set.status == ParameterSet.STATUS_FINISHED:
                    parameter_set.status = ParameterSet.STATUS_QUEUED
                    parameter_set.save()

        except ParameterSet.DoesNotExist:
            parameter_set = ParameterSet.objects.create(
                sample=self.sample,
                leaf=leaf,
                status=ParameterSet.STATUS_PROXIED,
                project=self.sample.project,
            )
            parameter_set.save()

        except ParameterSet.MultipleObjectsReturned:
            parameter_set = ParameterSet.objects.filter(
                sample=self.sample,
                leaf=leaf,
                project=self.sample.project,
            ).first()
            if parameter_set.status == ParameterSet.STATUS_FINISHED:
                parameter_set.status = ParameterSet.STATUS_QUEUED
                parameter_set.save()

        except IntegrityError:
            # Handle IntegrityError if it occurs, e.g., duplicate entry
            parameter_set = ParameterSet.objects.filter(
                sample=self.sample,
                leaf=leaf,
                project=self.sample.project,
            ).first()
            if parameter_set is None:
                parameter_set = ParameterSet.objects.create(
                    sample=self.sample,
                    leaf=leaf,
                    status=ParameterSet.STATUS_PROXIED,
                    project=self.sample.project,
                )
            else:
                if parameter_set.status == ParameterSet.STATUS_FINISHED:
                    parameter_set.status = ParameterSet.STATUS_QUEUED
                    parameter_set.save()

        except Exception as e:
            print(e)

        return parameter_set

    def create_mapping_run(
        self, leaf: SoftwareTreeNode, run_type: int, panel_pk: Optional[int] = None
    ) -> RunMain:
        parameter_set = self.anchor_parameter_set_leaf(leaf)

        if panel_pk is not None:
            panel = ReferencePanel.objects.get(pk=panel_pk)

        mapping_run = RunMain.objects.create(
            name=leaf.name,
            sample=self.sample,
            run_type=run_type,
            project=self.sample.project,
            parameter_set=parameter_set,
            host_depletion_performed=False,
            enrichment_performed=False,
            status=RunMain.STATUS_PREP,
            panel=panel if panel_pk is not None else None,
        )

        return mapping_run

    def control_mapping_run_from_leaf(self, leaf: SoftwareTreeNode) -> RunMain:
        """ """
        return self.create_mapping_run(leaf, RunMain.RUN_TYPE_CONTROL_MAPPING)

    def mapping_run_from_leaf(self, leaf: SoftwareTreeNode) -> RunMain:
        """ """
        return self.create_mapping_run(leaf, RunMain.RUN_TYPE_COMBINED_MAPPING)

    def mapping_request_run_from_leaf(self, leaf: SoftwareTreeNode) -> RunMain:
        """ """
        return self.create_mapping_run(leaf, RunMain.RUN_TYPE_MAP_REQUEST)

    def mapping_request_panel_run_from_leaf(
        self, leaf: SoftwareTreeNode, panel_pk: int
    ) -> RunMain:
        """ """
        return self.create_mapping_run(
            leaf, RunMain.RUN_TYPE_PANEL_MAPPING, panel_pk=panel_pk
        )

    def screening_run_from_leaf(self, leaf: SoftwareTreeNode) -> RunMain:
        """ """
        return self.create_mapping_run(leaf, RunMain.RUN_TYPE_SCREENING)


class RunMainWrapper:

    def __init__(self, run: RunMain):

        self.name = f"run {run.parameter_set.leaf.id_str}"

        self.record = run
        self.user = run.project.owner
        self.project = run.project
        self.sample = run.sample
        self.parameter_set = run.parameter_set
        self.pk = run.pk 

        if run.parameter_set is None or run.parameter_set.leaf is None:
            self.params_df = pd.DataFrame()

        else:
            utils_manager = Utils_Manager()
            self.params_df = utils_manager.get_leaf_parameters(run.parameter_set.leaf)

            self.params_df.drop_duplicates(["module", "software_name"], inplace=True)
            self.params_df.set_index("module", inplace=True)

        self.run_type = run.run_type
        self.panel = run.panel
        self.created_in = run.created_in
        self.runtime = run.runtime

    @staticmethod
    def capitalize_software(software_name: str) -> str:

        software_name_list = software_name.split(" ")
        software_name_list = [word.capitalize() for word in software_name_list]

        return " ".join(software_name_list)

    @staticmethod
    def process_software_name(software_name: str) -> str:
        """
        process software name
        """

        if software_name == "None":
            return "None"

        if "(" in software_name:
            software_name = software_name.split("(")[0]

        if "_" in software_name:
            software_name = software_name.split("_")[0]

        return RunMainWrapper.capitalize_software(software_name)

    def get_pipeline_software(self, pipeline_name: str):

        software_names = "None"

        if pipeline_name in self.params_df.index:

            softwares_column = self.params_df.loc[pipeline_name, "software_name"]

            if isinstance(softwares_column, str):
                softwares_column = [softwares_column]

            software_names = list(softwares_column)

            for i, software in enumerate(softwares_column):

                software_names[i] = self.process_software_name(software)

            software_names = "; ".join(software_names)

        return software_names

    def progress_display(self) -> str:

        if self.user.username == Constants.USER_ANONYMOUS:
            return mark_safe("report")

        run_log = self.run_progess_tracker()

        return mark_safe(run_log)

    @property
    def qc_performed(self) -> bool:
        return TelevirRunQC.objects.filter(run=self.record, performed=True).exists()

    @property
    def enrichemnt_performed(self) -> bool:
        return self.record.enrichment_performed

    @property
    def depletion_performed(self) -> bool:
        return self.record.host_depletion_performed

    @property
    def assembly_performed(self) -> bool:
        return RunAssembly.objects.filter(run=self.record).exists()

    @property
    def classification_performed(self) -> bool:
        return (
            ContigClassification.objects.filter(run=self.record).exists()
            and ReadClassification.objects.filter(run=self.record).exists()
        )

    @property
    def remapping_performed(self) -> bool:
        return ReferenceMap_Main.objects.filter(run=self.record).exists()

    @property
    def is_running(self) -> bool:
        return self.record.status == RunMain.STATUS_RUNNING

    @property
    def is_finished(self) -> bool:
        return self.record.status == RunMain.STATUS_FINISHED

    def run_progess_tracker(self) -> str:

        object_to_step_dict = {
            ConstantsSettings.PIPELINE_NAME_extra_qc: self.qc_performed,
            ConstantsSettings.PIPELINE_NAME_viral_enrichment: self.enrichemnt_performed,
            ConstantsSettings.PIPELINE_NAME_host_depletion: self.depletion_performed,
            ConstantsSettings.PIPELINE_NAME_assembly: self.assembly_performed,
            ConstantsSettings.PIPELINE_NAME_contig_classification: self.classification_performed,
            ConstantsSettings.PIPELINE_NAME_read_classification: self.classification_performed,
            ConstantsSettings.PIPELINE_NAME_remapping: self.remapping_performed,
        }

        finished_processing = (
            self.record.parameter_set.status == ParameterSet.STATUS_FINISHED
        )
        #

        finished_remapping = self.record.report == "finished"

        report_link = (
            '<a href="'
            + reverse(
                "sample_detail",
                args=[
                    self.record.project.pk,
                    self.record.sample.pk,
                    self.record.pk,
                ],
            )
            + '">'
            + "<i class='fa fa-bar-chart'></i>"
            + "</a>"
        )

        if finished_processing or finished_remapping:
            return report_link

        # Initialize progress tracker
        progress_html = ""

        # Iterate through the steps in the params_df
        for step in self.params_df.index:
            step_status = object_to_step_dict.get(step, None)

            if step_status is None:
                # If the step is not mapped, skip it
                continue

            if step_status:
                # Step is completed
                progress_html += (
                    f'<i class="fa fa-check" title="{step} completed"></i> '
                )
            elif self.is_running:
                # Step is running
                progress_html += (
                    f'<i class="fa fa-cog fa-spin" title="{step} running"></i> '
                )
            else:
                # Step is pending
                progress_html += (
                    f'<i class="fa fa-circle-o" title="{step} pending"></i> '
                )

        return mark_safe(progress_html)


class EmptyRemapMain:
    run = None
    sample = None
    merged_log = None
    performed = False
    found_total = 0
    coverage_minimum = 0
    coverage_maximum = 0
    success = False
    coverage_mean = ""
    missing_log_exists = False


class FinalReportWrapper:
    accid: str
    sample: PIProject_Sample
    coverage: float
    mapped_proportion: float

    media_fields = [
        "covplot",
        "refa_dotplot",
    ]

    # can take either FinalReport or EmptyRemapMain
    def __init__(self, report: FinalReport):
        """
        copy all attributes from report
        """

        for attr in dir(FinalReport):
            if not attr.startswith("__"):
                if attr == "objects":
                    continue
                try:
                    setattr(self, attr, getattr(report, attr))
                    if attr in self.media_fields:
                        setattr(self, attr, self.prep_for_static(getattr(report, attr)))
                except Exception as e:
                    raise e

        self.private_reads = 0
        self.run_index = report.run.pk if report.run else None
        self.data_exists = False
        self.control_flag = report.control_flag
        self.control_flag_str = report.control_flag_str
        self.first_in_group = False
        self.row_class_name = "secondary-row"
        self.display = "none"
        self.report_pk = report.pk
    
    @property
    def found_in(self):
        try:
            return RunMain.objects.filter(pk= self.run_index)
        except RunMain.DoesNotExist:
            return RunMain.objects.none()

    @staticmethod
    def prep_for_static(filepath: str) -> str:

        if STATIC_ROOT in filepath:
            return filepath.split(STATIC_ROOT)[-1]

        return filepath

    def update_private_reads(self, private_reads: int):
        self.private_reads = private_reads


class FinalReportCompound:
    def __init__(self, report: FinalReport):
        """
        copy all attributes from report
        """

        for attr in dir(FinalReport):
            if not attr.startswith("__"):
                if attr == "objects":
                    continue
                try:
                    setattr(self, attr, getattr(report, attr))
                except Exception as e:
                    raise e

        self.found_in = (
            RawReference.objects.filter(
            run__project__pk=report.run.project.pk,
            run__sample__pk=report.sample.pk,
            taxid=report.taxid,
            )
            .exclude(run__run_type=RunMain.RUN_TYPE_STORAGE)
            .distinct("run")
            .values_list("run", flat=True)
        )

        self.report_pk = report.pk
        self.found_in_str = self.get_identical_reports_ps(report)
        self.run_detail = self.get_report_rundetail(report)
        self.run_main = self.get_report_runmain(report)
        self.run_index = self.run_main.pk
        self.data_exists = self.check_data_exists(report)
        self.control_flag = report.control_flag
        self.control_flag_str = report.control_flag_str
        # self.control_flag_str = inform_control_flag(report, self.control_flag_str)
        self.private_reads = 0

        self.row_class_name = report.row_class_name
        self.first_in_group = report.first_in_group
        self.display = report.display

    def update_private_reads(self, private_reads: int):
        self.private_reads = private_reads

    def get_identical_reports_ps(self, report: FinalReport) -> str:
        """
        return text indicator of  all other runs this accession taxonomic id is found.
        """
        references_found_in = (
            RawReference.objects.filter(
                run__project__pk=report.run.project.pk,
                # run__run_type=RunMain.RUN_TYPE_PIPELINE,
                run__sample__pk=report.sample.pk,
                taxid=report.taxid,
            )
            .exclude(run__run_type=RunMain.RUN_TYPE_STORAGE)
            .distinct("run")
        )

        sets = set([r.run.parameter_set.leaf.pk for r in references_found_in])

        strings_return = []

        for ref in references_found_in:
            if ref.run is None or ref.run.parameter_set is None or ref.run.parameter_set.leaf is None:
                continue

            index_string = f"{ref.run.parameter_set.leaf.software_tree.global_index}-{ref.run.parameter_set.leaf.id_str}"

            if ref.run.run_type in RunMain.RUN_TYPE_MAPPINGS:
                index_string = "r" + index_string

            if ref.run == report.run:
                index_string = f"<b>{index_string}</b>"
            strings_return.append(index_string)

        if len(sets) == 0:
            return "M"

        return ", ".join([str(s) for s in strings_return])

    def check_data_exists(self, report: FinalReport) -> bool:
        if report.run is None:
            return False
        return report.run.data_deleted == False

    def get_report_rundetail(self, report: FinalReport) -> RunDetail:
        return RunDetail.objects.get(sample=report.sample, run=report.run)

    def get_report_runmain(self, report: FinalReport) -> Optional[RunMain]:
        return report.run


class FinalReportGroup:
    analysis_empty = False

    name: str
    total_counts_str: str
    private_counts: int
    max_shared_proportion: float
    private_proportion: float
    group_list: List[FinalReportWrapper]

    def __init__(
        self,
        name: str,
        total_counts: int,
        private_counts: int,
        shared_proportion: float,
        private_proportion: float,
        group_list: List[FinalReportWrapper],
        heatmap_path: str = "",
        heatmap_exists: bool = False,
        private_counts_exist: bool = True,
        analysis_empty=False,
    ):
        self.name = name
        self.total_counts = total_counts
        self.total_counts_str = f"total counts {total_counts}"
        self.private_counts = private_counts
        self.max_shared_proportion = shared_proportion
        self.private_proportion = round(private_proportion, 2)
        self.group_list = group_list
        self.heatmap_path = heatmap_path
        self.heatmap_exists = heatmap_exists
        self.max_private_reads = 0
        self.max_coverage = 0
        self.private_counts_exist = private_counts_exist
        self.js_heatmap_ready = False
        self.js_heatmap_data = None
        self.analysis_empty = analysis_empty
        self.has_multiple = True if len(group_list) > 1 else False
        self.toggle = (
            "off"
            if shared_proportion
            > PIConstantsSettings.SORT_GROUP_DISPLAY_DEFAULT_THRESHOLD_SHARED
            else "on"
        )

        self.update_max_coverage()

    

    def reports_have_private_reads(self) -> bool:
        for report in self.group_list:
            if report.private_reads > 0:
                return True
        return False

    def update_max_coverage(self):
        for report in self.group_list:
            if report.coverage > self.max_coverage:
                self.max_coverage = report.coverage

    def update_max_private_reads(self):
        for report in self.group_list:
            if report.private_reads > self.max_private_reads:
                self.max_private_reads = report.private_reads

    def set_unsorted(self):

        for report in self.group_list:
            report.row_class_name = "unsorted-row"
            report.first_in_group = False
            report.display = "table-row"


def check_project_params_exist(project: Projects) -> bool:
    """
    check if project parameters exist
    """

    query_set = Parameter.objects.filter(
        televir_project=project.pk, televir_project_sample=None
    )
    if query_set.count() == 0:
        return False
    return True


def duplicate_metagenomics_software(project: Projects, sample: PIProject_Sample):
    owner = project.owner
    project_exists = check_project_params_exist(project)
    if project_exists:
        project_call = project
        types_of_use = Software.TELEVIR_PROJECT_TYPES
    else:
        project_call = None
        types_of_use = Software.TELEVIR_GLOBAL_TYPES
    project_call = project if check_project_params_exist(project) else None
    query_set = Software.objects.filter(
        owner=owner,
        type_of_use__in=types_of_use,
        type_of_software__in=[
            Software.TYPE_SOFTWARE,
            Software.TYPE_INSAFLU_PARAMETER,
        ],
        is_obsolete=False,
        pipeline_step__name__in=ConstantsSettings.vect_pipeline_televir_metagenomics_for_parameters,
        technology__name=project.technology,
        parameter__televir_project=project_call,
        parameter__televir_project_sample=None,
    )

    project = Projects.objects.get(pk=project.pk)
    for software in query_set:
        software_parameters = Parameter.objects.filter(
            software=software,
        )

        software.pk = None
        if software.type_of_use == Software.TYPE_OF_USE_televir_global:
            software.type_of_use = Software.TYPE_OF_USE_televir_project
        else:
            software.type_of_use = Software.TYPE_OF_USE_televir_project_settings

        try:
            Software.objects.get(
                name=software.name,
                type_of_use=software.type_of_use,
                parameter__televir_project=project,
                parameter__televir_project_sample=sample,
                pipeline_step=software.pipeline_step,
            )

        except Software.MultipleObjectsReturned:
            pass

        except Software.DoesNotExist:
            software.save()
            for parameter in software_parameters:
                parameter.pk = None
                parameter.software = software
                parameter.televir_project = project
                parameter.televir_project_sample = sample
                parameter.save()


def set_control_reports(project_pk: int):
    """
    set control reports
    """

    try:
        project = Projects.objects.get(pk=project_pk)

        control_samples = PIProject_Sample.objects.filter(
            project=project, is_control=True
        )

        control_compound_raw_references = RawReferenceCompoundModel.objects.filter(
            sample__in=control_samples
        )

        control_unmapped = control_compound_raw_references.filter(
            mapped_raw_reference__isnull=True
        ).distinct("taxid").values_list("taxid", flat=True)
        control_unmapped = set(control_unmapped)

        control_mapped_no_report = control_compound_raw_references.filter(
            mapped_raw_reference__isnull=False,
            mapped_final_report__isnull=True,
        ).distinct("taxid").values_list("taxid", flat=True)
        control_mapped_no_report = set(control_mapped_no_report)

        control_mapped_with_report = control_compound_raw_references.filter(
            mapped_raw_reference__isnull=False,
            mapped_final_report__isnull=False,
        ).distinct("taxid").values_list("taxid", flat=True)
        control_mapped_with_report = set(control_mapped_with_report)

        control_reports = FinalReport.objects.filter(
            sample__in=control_samples
        ).distinct("taxid")

        control_report_taxids = control_reports.values_list("taxid", flat=True)
        control_report_taxids_set = set(control_report_taxids)

        other_reports = FinalReport.objects.filter(sample__project=project).exclude(
            sample__in=control_samples
        )

        for sample_report in other_reports:
            if sample_report.taxid in control_mapped_with_report:
                sample_report.control_flag = FinalReport.CONTROL_FLAG_PRESENT
            elif sample_report.taxid in control_mapped_no_report:
                sample_report.control_flag = FinalReport.CONTROL_FLAG_MAPPED_NO_REPORT
            elif sample_report.taxid in control_unmapped:
                sample_report.control_flag = FinalReport.CONTROL_FLAG_UNMAPPED
            else:
                sample_report.control_flag = FinalReport.CONTROL_FLAG_NONE

            sample_report.save()

        for report in control_reports:
            report.control_flag = FinalReport.CONTROL_FLAG_SOURCE
            report.save()

    except Exception as e:
        import traceback
        traceback.print_exc()   
        pass


def recover_assembly_contigs(run_main: RunMain, run_assembly: RunAssembly):
    """
    check contigs exist, if not, replace path with media path check again, if so, replace with media path.
    """
    ##
    assembly_contigs = run_assembly.assembly_contigs

    if not assembly_contigs:
        return

    assembly_contigs_exist = os.path.exists(assembly_contigs)

    if assembly_contigs_exist:
        return

    media_dir = infer_run_media_dir(run_main)

    if not media_dir:
        return

    if not assembly_contigs_exist:
        assembly_contigs = os.path.basename(assembly_contigs)
        assembly_contigs = os.path.join(media_dir, "assembly", assembly_contigs)
        assembly_contigs_exist = os.path.exists(assembly_contigs)
        if assembly_contigs_exist:
            run_assembly.assembly_contigs = assembly_contigs
            run_assembly.save()



def excise_paths_leaf_last(string_with_paths):
    """
    if the string has paths, find / and return the last
    """
    split_space = string_with_paths.split(" ")
    new_string = ""
    if len(split_space) > 1:
        for word in split_space:
            new_word = word
            if "/" in word:
                new_word = word.split("/")[-1]
            new_string += new_word + " "
        return new_string
    else:
        return string_with_paths

def teleflu_node_info(params_df, leaf: SoftwareTreeNode):

    node_info = {
        "pk": leaf.pk,
        "node": f"{leaf.software_tree.global_index}-{leaf.tree_index}",
        "tree": leaf.software_tree.global_index,
        "modules": [],
    }

    for pipeline_step in ConstantsSettings.vect_pipeline_televir_workflows_display:
        acronym = [x[0] for x in pipeline_step.split(" ")]
        acronym = "".join(acronym).upper()
        params = params_df[params_df.module == pipeline_step].to_dict("records")
        total_params = []
        command_dict = {}
        for param in params:
            
            software = param.get("software_name", "")
            software = software.split("_")[0]

            param_value = param.get("value", "")
            param_value = excise_paths_leaf_last(param_value)
            full_command = f"{software} {param_value}"
            command_dict[software] = param_value
            total_params.append(full_command)
        
        total_params = " | ".join(total_params)

        node_info["modules"].append(
            {
                "module": pipeline_step,
                "commands": total_params,
                "command_dict": command_dict,
                "short_name": acronym,
                "available": (
                    "software_on"
                    if pipeline_step in params_df.module.values
                    else "software_off"
                ),
            }
        )

    return node_info


############ MOVE REPORT SORTER OUT OF UTILITIES VIEWS ############


class ReportList:
    def __init__(self, reports: List[FinalReport]):
        self.reports = [FinalReportWrapper(report) for report in reports]
        self.private_reads = 0

    def __iter__(self):
        return iter(self.reports)

    def __len__(self):
        return len(self.reports)
    
    def __getitem__(self, index):
        return self.reports[index]


    def fetch_report_data(self, report_group: ReportGroup):
        """
        Set private reads for each report.
        """
        for report in self.reports:
            report_data = GroupReportData.objects.get(
                report__pk = report.report_pk, 
                report_group = report_group
            )
            report.private_reads = report_data.private_reads
            report.data_exists = report_data.data_exists
            report.found_in_runs = list(report_data.found_in.all())

        return self
    

    def sort_group_by_private_reads(self):
        """
        sort group by private reads
        """
        self.reports.sort(key=lambda x: x.private_reads, reverse=True)

        if len(self.reports) == 0:
            return self

        self.reports[0].first_in_group = True
        self.reports[0].row_class_name = "primary-row"
        self.reports[0].display = "table-row"

        return self

class EmptyRuns:

    def all(self):
        return self

    def filter(self, *args, **kwargs):
        return []

    def exclude(self, *args, **kwargs):
        return []

    def __len__(self):
        return 0

class ReportAggregateEmpty:

    def __init__(self):
        self.error_rate_available = False
        self.max_error_rate = 0
        self.quality_avg_available = 0
        self.max_quality_avg = 0
        self.max_mapped_proportion = 0
        self.max_coverage = 0
        self.max_windows_covered = 0
        self.overlap_heatmap_path = None
        self.overlap_heatmap_json = None
        self.runs= EmptyRuns()
        self.sort_performed = False
        self.shared_proportion_threshold= 0
        self.clade_heatmap_json = None
        self.tree_plot_path= None
        self.overlap_pca_exists = False
        self.overlap_pca_path = None

    @property
    def n_reports_analyzed(self):
        return 0
    
    @property
    def report_groups(self):
        return ReportGroup.objects.none()

    @property
    def private_reads_available(self):
        return False


class ReportSorter:
    analysis_filename = "overlap_analysis_{}.tsv"
    all_clade_filename = "all_clades_{}.tsv"
    report_dict: Dict[str, FinalReport]
    excluded_dict: Dict[str, FinalReport]
    error_rate_available: bool

    def __init__(
        self,
        sample: PIProject_Sample,
        reports: List[FinalReport],
        report_layout_params: LayoutParams,
        force=False,
        level=0,
        filter = True
    ):
        self.sample = sample
        self.analysis_empty = False
        self.max_error_rate = 0
        self.max_quality_avg = 1
        self.max_mapped_prop = 0
        self.max_coverage = 0
        self.max_windows_covered = 1
        self.report_layout_params = report_layout_params

        if filter:
            reports = self.filter_reports(reports)
          
        self.reports: List[FinalReport] = reports

        self.error_rate_available = self.assess_error_rate_available()
        self.quality_avg_available = self.assess_quality_avg_available()
        self.assess_max_mapped_prop()
        self.assess_max_coverage()
        self.reference_clade = self.generate_reference_clade(report_layout_params)

        self.report_dict = {}
        self.excluded_dict = {}

        for report in reports:
            if report.accid is None:
                continue
            if self.retrieved_mapped_subset(report):
                self.report_dict[report.accid] = report
            else:
                self.excluded_dict[report.accid] = report
         
        self.level = level

        self.clustering_model_type = TelevirParameters.get_clustering_model(self.sample.project.pk) 
        self.metadata_df = self.prep_metadata_df()

        self.overlap_manager = ReadOverlapManager(
            self.metadata_df,
            self.reference_clade,
            self.media_dir,
            str(self.sample.pk),
            force_tree_rebuild=force,
            max_reads=PIConstantsSettings.MAX_READS_INPUT,
            clustering_model_type=self.clustering_model_type,
        )

        self.fasta_files = self.metadata_df.file.tolist()
        self.reports_available = len(self.report_dict) > 0 or len(self.excluded_dict) > 0
        self.fasta_files = self.metadata_df.file.tolist()

        #####################################
        #####################################
        self.logger = logging.getLogger(__name__)
        self.logger.info("ReportSorter: {}".format(self.media_dir))
        self.logger.setLevel(logging.DEBUG)


    @property
    def media_dir(self):
        return self.sample.media_dir

    @property
    def all_clades_df_path(self):
        return os.path.join(self.media_dir, self.all_clade_filename)

    @property
    def analysis_df_path(self):
        return os.path.join(
            self.media_dir,
            self.analysis_filename.format(
            self.report_layout_params.shared_proportion_threshold
            ),
        )

    @property
    def tree_plot_path(self):
        path = self.overlap_manager.tree_plot_path
        if os.path.exists(path):
            return "/media/" + path.split("media/")[-1]
        return path

    @property
    def tree_plot_exists(self):
        return os.path.exists(self.overlap_manager.tree_plot_path)

    @property
    def overlap_heatmap_path(self):
        path = self.overlap_manager.overlap_matrix_plot_path
        if os.path.exists(path):
            return "/media/" + path.split("media/")[-1]
        return path

    @property
    def overlap_heatmap_exists(self):
        return os.path.exists(self.overlap_manager.overlap_matrix_plot_path)

    @property
    def overlap_pca_path(self):
        path = self.overlap_manager.overlap_pca_plot_path
        if os.path.exists(path):
            return "/media/" + path.split("media/")[-1]
        return path

    @property
    def overlap_pca_exists(self):
        return os.path.exists(self.overlap_manager.overlap_pca_plot_path)    
    
    @property
    def sort_performed(self):
        return self.analysis_empty == False

    @property
    def project(self):
        if self.sample.project is None:
            raise ValueError("Sample has no associated project.")
        return self.sample.project
    

    def filter_reports(self, reports: List[FinalReport]):
        """
        Description filter based on settings flagsa"""
        from django.db.models import Q

        flags = TelevirParameters.get_report_filters(self.project.pk)
        queries= []

        if not flags:
            return reports

        for flag in flags:
            queries.append(Q(description__icontains=flag))

        if queries:
            queries = Q(*queries, _connector=Q.OR)
            reports = [report for report in reports if FinalReport.objects.filter(pk=report.pk).exclude(queries).exists()]
                
        return reports

    def build_tree(self):
        if self.reports_available:
            self.overlap_manager.build_tree()

    def update_max_error_rate(self, report: FinalReport):
        """
        update max error rate"""
        if report.error_rate is None:
            return

        if report.error_rate > self.max_error_rate:
            self.max_error_rate = report.error_rate

    def update_max_quality_avg(self, report: FinalReport):
        """
        update max quality avg"""
        if report.quality_avg is None:
            return

        if report.quality_avg > self.max_quality_avg:
            self.max_quality_avg = report.quality_avg

    def update_max_mapped_prop(self, report: FinalReport):
        """
        update max quality avg"""
        if report.mapped_proportion is None:
            return

        if report.mapped_proportion > self.max_mapped_prop:
            self.max_mapped_prop = report.mapped_proportion

    def update_max_coverage(self, report: FinalReport):
        """
        update max quality avg"""
        if report.coverage is None:
            return

        if report.coverage > self.max_coverage:
            self.max_coverage = report.coverage

    def update_max_windows_covered(self, report: FinalReport):
        """
        update max quality avg"""
        if report.windows_covered is None:
            return

        windows_covered = report.windows_covered
        if "/" in report.windows_covered:
            windows_covered = report.windows_covered.split("/")
            try:
                windows_covered = int(windows_covered[0]) / int(windows_covered[1])
            except Exception as e:
                print(e)
                windows_covered = 0
        else:
            windows_covered = int(windows_covered)

        if windows_covered > self.max_windows_covered:
            self.max_windows_covered = windows_covered

    def assess_max_mapped_prop(self):
        for report in self.reports:
            self.update_max_mapped_prop(report)

    def assess_max_coverage(self):
        for report in self.reports:
            self.update_max_coverage(report)

    def assess_error_rate_available(self):
        if not self.reports:
            return False
        for report in self.reports:
            if report.error_rate is None:
                return False
            self.update_max_error_rate(report)

        return True

    def assess_quality_avg_available(self):
        if not self.reports:
            return False

        for report in self.reports:
            if report.quality_avg is None:
                return False
            self.update_max_quality_avg(report)

        return True

    @staticmethod
    def generate_reference_clade(layout_params: LayoutParams):
        """
        Return reference clade"""

        ref_clade = Clade(
            name="ref",
            leaves=[],
            private_proportion=layout_params.read_overlap_threshold,
            total_proportion=0,
            group_counts=0,
            private_counts=0,
            shared_proportion_std=layout_params.shared_proportion_threshold,
            shared_proportion_min=layout_params.shared_proportion_threshold,
            shared_proportion_max=layout_params.shared_proportion_threshold,
            overlap_df=pd.DataFrame(),
        )

        return ref_clade

    def retrieved_mapped_subset(self, report: FinalReport):
        """
        Return subset of retrieved and mapped reads
        """
        if report.depth == 0:
            return None

        try:
            simple_accid = simplify_name(report.accid)

            mapped_ref = ReferenceMap_Main.objects.get(
                reference=simple_accid, run=report.run
            )

            if not mapped_ref.mapped_subset_r1_fasta:
                return None

            if os.path.exists(mapped_ref.mapped_subset_r1_fasta):
                return mapped_ref.mapped_subset_r1_fasta

        except ReferenceMap_Main.DoesNotExist:
            return None

        except Exception as e:
            print(e)
            return None

    def retrieved_mapped_bam(self, report: FinalReport):
        """
        Return subset of retrieved and mapped reads
        """
        if report.depth == 0:
            return None

        try:
            simple_accid = simplify_name(report.accid)

            mapped_ref = ReferenceMap_Main.objects.get(
                reference=simple_accid, run=report.run
            )

            if not mapped_ref.bam_file_path:
                return None

            if os.path.exists(mapped_ref.bam_file_path):
                return mapped_ref.bam_file_path

        except ReferenceMap_Main.DoesNotExist:
            return None

        except Exception as e:
            print(e)
            return None

    def prep_metadata_df(self):
        """
        Return metadata dataframe
        columns: filename, description, accid
        """
        metadata_dict = []

        for report in self.reports:
            accid = report.accid
            description = report.description
            mapped_subset_r1 = self.retrieved_mapped_subset(report)
            mapped_bam = self.retrieved_mapped_bam(report)
            # f"samtools view -F 0x4 {self.read_map_sorted_bam} | cut -f 1 | sort | uniq > {self.mapped_reads_file}"
            if not mapped_subset_r1:
                continue
            filename = mapped_subset_r1
            metadata_dict.append(
                {
                    "file": filename,
                    "description": description,
                    "accid": accid,
                    "bam": mapped_bam,
                }
            )

        metadata_df = pd.DataFrame(metadata_dict)

        if metadata_df.empty:
            metadata_df = pd.DataFrame(columns=["file", "description", "accid", "bam"])

        return metadata_df

    def update_report_excluded_dicts(self, overlap_manager: ReadOverlapManager):
        new_report_dict = {}

        for accid, report in self.report_dict.items():
            if accid in overlap_manager.excluded_leaves:
                self.excluded_dict[accid] = report
            else:
                new_report_dict[accid] = report

        self.report_dict = new_report_dict

    def check_all_accids_analyzed(self, df: pd.DataFrame):
        """
        Return True if all accids have been analyzed
        """
        for accid in self.report_dict:
            if accid not in df.leaf.tolist():
                return False

        return True

    def check_parsed(self):
        overlap_manager = ReadOverlapManager(
            self.metadata_df,
            self.reference_clade,
            self.media_dir,
            str(self.sample.pk),
            max_reads=PIConstantsSettings.MAX_READS_INPUT,
        )

        if not os.path.exists(overlap_manager.distance_matrix_path):
            return False
        
        if not os.path.exists(overlap_manager.clade_statistics_path):
            return False
        
        if not overlap_manager.all_accs_analyzed():
            return False

        return True

    def check_analysis_exists(self):
        """
        Return True if analysis exists
        """
        if self.analysis_df_path is None:
            return False

        if not os.path.exists(self.analysis_df_path):
            return False

        return True

    def check_analyzed(self):
        """
        Return True if all accids have been analyzed
        """
        if not self.check_analysis_exists():
            return False

        if not self.check_parsed():
            return False

        return True

    def wrap_report(self, report: FinalReport) -> FinalReportWrapper:
        return FinalReportWrapper(report)

    def wrap_group_reports(self, report_group: FinalReportGroup) -> FinalReportGroup:
        report_group.group_list = [
            self.wrap_report(report) for report in report_group.group_list
        ]
        return report_group

    def wrap_group_list_reports(
        self, report_groups: List[FinalReportGroup]
    ) -> List[FinalReportGroup]:
        return [self.wrap_group_reports(report_group) for report_group in report_groups]

    def sort_group_by_private_reads(self, group: FinalReportGroup) -> FinalReportGroup:
        """
        sort group by private reads
        """
        group.group_list.sort(key=lambda x: x.private_reads, reverse=True)

        if len(group.group_list) == 0:
            return group

        group.group_list[0].first_in_group = True
        group.group_list[0].row_class_name = "primary-row"
        group.group_list[0].display = "table-row"

        return group

    def sort_group_by_coverage(self, group: FinalReportGroup) -> FinalReportGroup:
        """
        sort group by private reads
        """
        group.group_list.sort(key=lambda x: x.coverage, reverse=True)

        if len(group.group_list) == 0:
            return group

        group.group_list[0].first_in_group = True
        group.group_list[0].row_class_name = "primary-row"
        group.group_list[0].display = "table-row"

        return group

    def sort_group_list_reports(
        self, report_groups: List[FinalReportGroup]
    ) -> List[FinalReportGroup]:
        """
        sort group list reports
        """
        return [
            self.sort_group_by_coverage(report_group) for report_group in report_groups
        ]

    def read_overlap_analysis(self, force: bool = False):
        """
        Return read overlap analysis as dataframe
        columns: leaf (accid), clade, read_count, group_count
        """
        ### time operations
        self.logger.info("generating tree")
        self.build_tree()
        self.logger.info("getting leaf clades")
        clades = self.overlap_manager.get_leaf_clades(force=force)

        self.update_report_excluded_dicts(self.overlap_manager)

        return clades
    
    def reports_aggregate_register(self, report_layout_params: LayoutParams, run_main: Optional[RunMain] = None):
        """
        register in table
        """

        print("Registering report aggregate for sample: {}".format(self.sample.pk))
        self.sort_reports_save()

        sorted_reports = self.get_reports_compound()
        print("Sorted reports: {}".format([report.name for report in sorted_reports]))
        excluded_reports_exist = self.check_excluded_exist()
        empty_reports = self.get_reports_empty()

        if excluded_reports_exist and self.analysis_empty is False:
            if len(empty_reports.group_list) > 0:
                sorted_reports.append(empty_reports)

        clade_heatmap_json = self.clade_heatmap_json(
            to_keep=[report_group.name for report_group in sorted_reports]
        )
        print("Clade heatmap JSON: {}".format(clade_heatmap_json))
        #########
        private_reads_available = False
        for group in sorted_reports:
            if group.reports_have_private_reads():
                private_reads_available = True
                break
        
        print("Private reads available: {}".format(private_reads_available))

        with transaction.atomic():
            report_aggregate = ReportAggregate.objects.create(
                sample = self.sample,
                run = run_main,
                max_error_rate = self.max_error_rate,
                error_rate_available = self.error_rate_available,
                max_quality_avg = self.max_quality_avg,
                quality_avg_available = self.quality_avg_available,
                max_mapped_proportion = self.max_mapped_prop,
                max_coverage = self.max_coverage,
                max_windows_covered = self.max_windows_covered,
                _shared_proportion_threshold = report_layout_params.shared_proportion_threshold,
                tree_plot_path = self.tree_plot_path,
                tree_plot_exists = self.tree_plot_exists,
                overlap_heatmap_path = self.overlap_heatmap_path,
                overlap_heatmap_json = clade_heatmap_json,
                overlap_heatmap_exists = self.overlap_heatmap_exists,
                overlap_pca_path = self.overlap_pca_path,
                overlap_pca_exists = self.overlap_pca_exists,
                reports_available = self.reports_available,
                sort_performed = self.sort_performed,
            )

            report_aggregate.save()
        
            for group in sorted_reports:
                report_group = ReportGroup.objects.create(
                    aggregator=report_aggregate,
                    name=group.name,
                    total_counts=group.total_counts, 
                    private_counts = group.private_counts,
                    private_counts_exist = group.private_counts_exist,
                    private_reads_available = private_reads_available,
                    shared_proportion = group.max_shared_proportion,
                    private_proportion = group.private_proportion,
                    max_private_reads = group.max_private_reads,
                    max_coverage = group.max_coverage,
                    analysis_empty = group.analysis_empty,
                    has_multiple = group.has_multiple,
                    toggle = group.toggle if len(group.group_list) > 1 else "on",
                    overlap_heatmap_json = group.js_heatmap_data,
                )
                report_group.save()
                taxa = []
                reports = []

                for report in group.group_list:
                    actual_report = FinalReport.objects.get(pk=report.report_pk)
                    report_group.reports.add(actual_report)
                    reports.append(actual_report)

                    report_data = GroupReportData.objects.create(
                        report = actual_report,
                        report_group = report_group,
                        private_reads = report.private_reads, # report wrapper
                        data_exists = report.data_exists, # compouns report
                    )
                    report_data.save()

                    for run in report.found_in: # compound report
                        report_data.found_in.add(run)
                        report_aggregate.runs.add(run)

                    taxa.append(actual_report.taxid)

                if len(taxa) == 0:
                    continue
                
                references = {
                    taxid: ReferenceTaxid.objects.get(taxid=taxid) for taxid in taxa
                }
                species = {
                    taxid: ref.tax_species for taxid, ref in references.items()
                }
                from collections import Counter
                species_counter = Counter(species.values())
                reports_sorted_cov = sorted(reports, key=lambda x: x.coverage, reverse=True)
                
                report_group.main_species = species[reports_sorted_cov[0].taxid]
                report_group.main_species_percentage = species_counter[report_group.main_species] / len(species)
                report_group.save()


    def sort_reports_save(self, force=False):
        """
        Return sorted reports
        """
        if self.reports_available is False:
            return self.return_no_analysis()

        try:
            assert self.overlap_manager.tree_manager is not None
        except AttributeError as e:
            print(e)
            return self.return_no_analysis()


        overlap_analysis = self.read_overlap_analysis(force=True)
        self.overlap_manager.plot_pca_full(overlap_analysis)
        overlap_analysis.to_csv(self.analysis_df_path, sep="\t", index=False)

        self.overlap_manager.get_private_reads_no_duplicates()

        overlap_groups = list(overlap_analysis.groupby(["total_counts", "clade"]))[::-1]

        clades_to_keep = []

        for group in overlap_groups:
            group_df = group[1]

            group_accids = group_df.leaf.tolist()
            group_accids = [x for x in group_accids if x in self.report_dict]
            group_list = [self.report_dict[accid] for accid in group_accids]
            # sort by coverage
            group_list.sort(key=lambda x: x.coverage, reverse=True)
            name = group_df.clade.iloc[0]
            if len(group_list):

                clades_to_keep.append(name)
                if len(group_list) > 1:

                    pairwise_shared_within_clade = (
                        self.overlap_manager.within_clade_shared_reads(clade=name)
                    )

                    self.overlap_manager.plot_pairwise_shared_clade_reads(
                        pairwise_shared_within_clade, subplot=True, clade_str=name
                    )

        pairwise_shared_among_clade = self.overlap_manager.between_clade_shared_reads(
            clades_filter=clades_to_keep
        )

        self.overlap_manager.plot_pairwise_shared_clade_reads(
            pairwise_shared_among_clade
        )

    def get_reports_private_reads(
        self, report_groups: List[FinalReportGroup]
    ) -> List[FinalReportGroup]:
        """
        Update reports with private reads
        """
        accid_df = pd.read_csv(self.overlap_manager.accid_statistics_path, sep="\t")

        if "private_reads" not in accid_df.columns:
            report_groups = self.wrap_group_list_reports(report_groups)
            return report_groups

        for report_group in report_groups:
            new_group_list = []
            for report_original in report_group.group_list:
                report = self.wrap_report(report_original)
                if report.accid not in accid_df.accid.tolist():
                    new_group_list.append(report)
                    continue

                accid_df_accid = accid_df[accid_df.accid == report.accid]
                private_reads = accid_df_accid.private_reads.iloc[0]
                report.update_private_reads(private_reads)
                new_group_list.append(report)
            report_group.group_list = new_group_list
            report_group.update_max_private_reads()

        return report_groups

    def get_sorted_reports(self) -> List[FinalReportGroup]:

        if os.path.exists(self.analysis_df_path):
            overlap_analysis = pd.read_csv(self.analysis_df_path, sep="\t")
        else:
            overlap_analysis = self.read_overlap_analysis()

        overlap_groups = list(overlap_analysis.groupby(["total_counts", "clade"]))[::-1]
        sorted_reports = []

        for group in overlap_groups:
            group_df = group[1]

            group_accids = group_df.leaf.tolist()
            group_accids = [x for x in group_accids if x in self.report_dict]
            group_list = [self.report_dict[accid] for accid in group_accids]
            # sort by coverage
            group_list.sort(key=lambda x: x.coverage, reverse=True)
            name = group_df.clade.iloc[0]
            group_heatmap = self.overlap_manager.get_media_path_heatmap_clade(name)
            group_heatmap_exists = os.path.exists(group_heatmap)

            if group_heatmap_exists:
                group_heatmap = "/media/" + group_heatmap.split("media/")[-1]

            if len(group_list):

                private_counts_present = "private_counts" in group_df.columns
                private_counts = 0
                if private_counts_present:
                    private_counts = group_df.private_counts.iloc[0]

                report_group = FinalReportGroup(
                    name=name,
                    total_counts=group_df.total_counts.iloc[0],
                    private_counts=private_counts,
                    shared_proportion=group_df.shared_proportion.iloc[0],
                    private_proportion=group_df.private_proportion.iloc[0],
                    group_list=group_list,
                    heatmap_path=group_heatmap,
                    heatmap_exists=group_heatmap_exists,
                    private_counts_exist=private_counts_present,
                )
                sorted_reports.append(report_group)

        # sort groups by max coverage among group

        if len(sorted_reports) == 0:
            return self.return_no_analysis()

        def get_private_proportion(group: FinalReportGroup):
            return group.private_proportion

        def get_group_max_coverage(group: FinalReportGroup):
            return group.max_coverage

        sorted_groups: List[FinalReportGroup] = sorted(
            sorted_reports, key=get_group_max_coverage, reverse=True
        )

        sorted_groups = self.get_reports_private_reads(sorted_groups)
        sorted_groups = self.sort_group_list_reports(sorted_groups)
        sorted_groups = self.prep_heatmap_data_several(sorted_groups)

        return sorted_groups

    def read_shared_matrix(self) -> pd.DataFrame:
        """
        read accession shared reads matrix
        """
        try:
            distance_matrix = pd.read_csv(
                self.overlap_manager.shared_prop_matrix_path, index_col=0
            )
            return distance_matrix
        except Exception as e:
            return pd.DataFrame()

    def read_clade_shared_matrix(self):
        """
        read clade shared matrix
        """
        try:
            clade_shared_matrix = pd.read_csv(
                self.overlap_manager.clade_shared_prop_matrix_path, index_col=0
            )

            # fill diagonal with 1s
            for i in range(clade_shared_matrix.shape[0]):
                clade_shared_matrix.iloc[i, i] = 1

            return clade_shared_matrix

        except Exception as e:
            return None

    def prep_heatmap_data_within_clade(
        self, report_group: FinalReportGroup, distance_matrix: pd.DataFrame
    ) -> List[Dict[str, Union[str, float]]]:
        """
        prepare heatmap data to be used to create javascript heatmap"""

        group_members = report_group.group_list
        group_members_accids = [member.accid for member in group_members]

        distance_matrix = distance_matrix[
            distance_matrix.index.isin(group_members_accids)
        ]
        distance_matrix = distance_matrix[group_members_accids]

        json_data = self.prep_heatmap_data(distance_matrix)

        return json_data

    def prep_heatmap_data(self, distance_matrix: pd.DataFrame) -> List[Dict[str, Union[str, float]]]:
        """
        """

        distance_matrix = distance_matrix.fillna(0)

        # Convert the DataFrame to JSON
        json_data = []

        # Calculate row sums
        row_sums = distance_matrix.sum(axis=1)

        # Sort rows by row sums in descending order
        sorted_row_index = row_sums.sort_values(ascending=False).index

        # Sort rows
        distance_matrix = distance_matrix.reindex(sorted_row_index)

        # Sort columns using the same order as rows
        distance_matrix = distance_matrix.reindex(sorted_row_index, axis=1)

        for ix, row in distance_matrix.iterrows():
            for col, value in row.items():
                json_data.append({"x": ix, "y": col, "value": value})

        #json_data = json.dumps(json_data)

        return json_data

    def prep_heatmap_data_several(self, report_groups: List[FinalReportGroup]):
        """
        prepare heatmap data to be used to create javascript heatmap
        """
        distance_matrix = self.read_shared_matrix()

        if distance_matrix.empty is True:
            return report_groups

        for report_group in report_groups:
            try:
                json_data = self.prep_heatmap_data_within_clade(
                    report_group, distance_matrix
                )
                report_group.js_heatmap_data = json_data
                report_group.js_heatmap_ready = True
            except Exception as e:

                report_group.js_heatmap_ready = False
                report_group.js_heatmap_data = None

        return report_groups

    def clade_heatmap_json(self, to_keep=Optional[List[str]]):

        distance_matrix = self.read_clade_shared_matrix()

        if distance_matrix is None:
            return None

        try:
            distance_matrix = distance_matrix.loc[to_keep, to_keep]
        except KeyError as e:
            print(e)
            return None

        return self.prep_heatmap_data(distance_matrix)

    def return_no_analysis(self) -> List[FinalReportGroup]:
        report_group = FinalReportGroup(
            name="Full report, no overlap analysis",
            total_counts=0,
            private_counts=0,
            shared_proportion=0,
            private_proportion=0,
            group_list=[self.wrap_report(report) for report in self.reports],
            analysis_empty=True,
        )
        self.analysis_empty = True
        report_group = self.wrap_group_reports(report_group)
        report_group.set_unsorted()
        return [report_group]

    def get_reports(self) -> List[FinalReportGroup]:
        """
        Return sorted reports
        """
        if self.reports_available is False:
            return self.return_no_analysis()

        if self.metadata_df.empty:
            return self.return_no_analysis()

        if not self.check_analyzed():
            report_group = FinalReportGroup(
                name="Full report, no overlap analysis",
                total_counts=0,
                private_counts=0,
                shared_proportion=0,
                private_proportion=0,
                group_list=[self.wrap_report(report) for report in self.reports],
                analysis_empty=True,
            )

            self.analysis_empty = True
            report_group = self.wrap_group_reports(report_group)
            report_group.set_unsorted()
            return [report_group]

        return self.get_sorted_reports()

    def get_reports_compound(self) -> List[FinalReportGroup]:
        reports = self.get_reports()

        if len(reports) == 0:
            return []

        for report_group in reports:
            new_list = []
            for wrapped_report in report_group.group_list:
                report_compound = FinalReportCompound(wrapped_report)
                report_compound.update_private_reads(wrapped_report.private_reads)
                new_list.append(report_compound)

            report_group.group_list = new_list

        return reports


    def check_excluded_exist(self) -> bool:
        """return True if there are excluded reports"""

        if len(self.excluded_dict) > 0:
            return True

        return False

    def get_reports_empty(self) -> FinalReportGroup:
        """return reports in excluded report_dict"""

        reports = list(self.excluded_dict.values())

        report_group = FinalReportGroup(
            name="Excluded",
            total_counts=0,
            private_counts=0,
            shared_proportion=0,
            private_proportion=0,
            group_list=reports,
        )

        report_group = self.wrap_group_reports(report_group)
        report_group.set_unsorted()

        return report_group


def run_reference_overlap_analysis(sample: PIProject_Sample, parameter_set: ParameterSet):
    final_reports = FinalReport.objects.filter(sample=sample).order_by(
        "-coverage"
    )
    #
    report_layout_params = TelevirParameters.get_report_layout_params(
        project_pk=parameter_set.project.pk
    )

    if final_reports.exists() is False:
        return


    runs = RunMain.objects.filter(parameter_set=parameter_set).exclude(run_type=RunMain.RUN_TYPE_STORAGE)
    
    for run in runs:

        final_reports_run = FinalReport.objects.filter(
            sample=parameter_set.sample, run=run
        ).order_by("-coverage")
        #
        report_sorter = ReportSorter(
            parameter_set.sample, final_reports_run, report_layout_params, filter=True
        )
        report_sorter.sort_reports_save()
        report_sorter.reports_aggregate_register(report_layout_params, run)


    final_reports = final_report_best_cov_by_accid(final_reports)
    report_sorter = ReportSorter(
        parameter_set.sample, final_reports, report_layout_params, filter=True
    )
    report_sorter.build_tree()
    report_sorter.sort_reports_save()
    report_sorter.reports_aggregate_register(report_layout_params)


def calculate_reports_overlaps(sample: PIProject_Sample, force=False):
    """
    calculate reports overlaps
    """
    final_reports = FinalReport.objects.filter(sample=sample)
    print("Number of final reports: {}".format(final_reports.count()))
    report_layout_params = TelevirParameters.get_report_layout_params(
        project_pk=sample.project.pk
    )

    final_reports = final_report_best_cov_by_accid(final_reports)
    report_sorter = ReportSorter(
        sample, final_reports, report_layout_params, force=force, filter=True
    )

    report_sorter.reports_aggregate_register(report_layout_params)


def final_report_best_cov_by_accid(reports: QuerySet) -> QuerySet:
    """
    get the best coverage report for each accid
    """

    pk_to_keep = []
    for accid in set(reports.values_list("accid", flat=True)):
        best_report = reports.filter(accid=accid).order_by("-coverage").first()
        pk_to_keep.append(best_report.pk)

    return reports.filter(pk__in=pk_to_keep)


class ReferenceManager:
    def __init__(self):
        pass


class RawReferenceCompound:
    def __init__(self, raw_reference: RawReference):

        self.sample_id = raw_reference.run.sample.pk
        self.selected_mapped_pk = raw_reference.id
        self.taxid = raw_reference.taxid
        self.accid = raw_reference.accid
        self.description = raw_reference.description
        self.family = []
        self.runs = []
        self.manual_insert = False
        self.mapped_final_report: Optional[FinalReport] = None
        self.mapped_raw_reference: Optional[RawReference] = None
        self.standard_score = 0
        self.ensemble_ranking = None
        self.global_ranking = None
        self.reads_counts = 0
        self.contig_counts = 0


        if raw_reference.run.sample is not None:
            self.find_across_sample(raw_reference.run.sample)
            self.find_mapped(raw_reference.run.sample)

        self.determine_runs()

    def find_across_sample(self, sample: PIProject_Sample):
        """
        find across sample
        """
        across_sample = RawReference.objects.filter(
            taxid=self.taxid,
            accid=self.accid,
            description=self.description,
            run__sample=sample,
        ).values_list("pk", flat=True)

        for raw_reference in across_sample:
            self.family.append(raw_reference)

    def determine_runs(self):
        """
        determine runs
        """
        family_refs = (
            RawReference.objects.filter(
                pk__in=self.family, run__run_type=RunMain.RUN_TYPE_PIPELINE
            )
            .exclude(run=None)
            .distinct("run")
        )
        self.runs = [x.run for x in family_refs]

    def determine_manual_insert(self):
        """
        determine if manual insert
        """
        self.manual_insert = (
            RawReference.objects.filter(pk__in=self.family)
            .exclude(run__run_type=RunMain.RUN_TYPE_PIPELINE)
            .exists()
        )

    def find_mapped(self, sample: PIProject_Sample):
        """
        find mapped, get the first, sorted by coverage
        """

        self.mapped_final_report = (
            FinalReport.objects.filter(
                taxid=self.taxid,
                accid=self.accid,
                sample=sample,
            )
            .order_by("-coverage")
            .first()
        )

        self.mapped_raw_reference = (
            RawReference.objects.filter(
                taxid=self.taxid,
                accid=self.accid,
                run__sample=sample,
                status=RawReference.STATUS_MAPPED,
            )
            .exclude(
                run__run_type__in=[RunMain.RUN_TYPE_SCREENING, RunMain.RUN_TYPE_STORAGE]
            )
            .first()
        )

    @property
    def mapped_html(self):

        if self.mapped_final_report is None and self.mapped_raw_reference is None:
            return mark_safe(
                '<a><i class="fa fa-times" title="unmapped"></i> Unmapped</a>'
            )

        if self.mapped_final_report is not None:
            run = self.mapped_final_report.run

            return mark_safe(
                '<a href="'
                + reverse(
                    "sample_detail",
                    args=[run.sample.project.pk, run.sample.pk, run.pk],
                )
                + '" title="workflow link">'
                + '<i class="fa fa-check-circle"></i>'
                + " Mapped"
                + "</a>"
            )

        elif self.mapped_raw_reference is not None:
            run = self.mapped_raw_reference.run
            return mark_safe(
                '<a href="'
                + reverse(
                    "sample_detail",
                    args=[run.sample.project.pk, run.sample.pk, run.pk],
                )
                + '" title="workflow link">'
                + "<i class='fa fa-circle-o'></i>"
                + " Mapped, 0 reads"
                + "</a>"
            )

    @property
    def run_count(self):
        return len(self.runs)

    @property
    def runs_str(self):
        return ", ".join([str(r.parameter_set.leaf.id_str) for r in self.runs])


class RawReferenceUtils:
    def __init__(
        self,
        sample: Optional[PIProject_Sample] = None,
        project: Optional[Projects] = None,
    ):
        self.sample_registered = sample
        self.project_registered = project
        self.runs_found = 0
        self.list_tables: List[pd.DataFrame] = []
        self.merged_table: pd.DataFrame = pd.DataFrame(
            columns=["read_counts", "contig_counts", "taxid", "accid", "description"]
        )

    def references_table_from_query(
        self, references: Union[QuerySet, List[RawReference]]
    ) -> pd.DataFrame:
        table = []
        for ref in references:
            table.append(
                {
                    "taxid": ref.taxid,
                    "accid": ref.accid,
                    "description": ref.description,
                    "counts_str": ref.counts,
                    "read_counts": ref.read_counts,
                    "contig_counts": ref.contig_counts,
                }
            )

        if len(table) == 0:
            return pd.DataFrame(
                columns=[
                    "taxid",
                    "accid",
                    "description",
                    "counts_str",
                    "read_counts",
                    "contig_counts",
                ]
            )

        references_table = pd.DataFrame(table)

        references_table["read_counts"] = references_table["read_counts"].astype(float)
        references_table["contig_counts"] = references_table["contig_counts"].astype(
            float
        )

        # references_table = references_table[references_table["read_counts"] > 1]
        references_table = references_table[references_table["accid"] != "-"]
        references_table = references_table[references_table["accid"] != ""]
        references_table = references_table.sort_values(
            ["contig_counts", "read_counts"], ascending=[False, False]
        )

        references_table["sort_rank"] = range(1, references_table.shape[0] + 1)

        return references_table

    def run_references_standard_score_reads(
        self,
        references_table: pd.DataFrame,
    ) -> pd.DataFrame:

        if references_table.shape[0] == 0:
            return pd.DataFrame(
                columns=list(references_table.columns) + ["read_counts_standard_score"]
            )

        if max(references_table["read_counts"]) == 0:
            references_table["read_counts_standard_score"] = 1
            return references_table

        references_table["read_counts"] = references_table["read_counts"].astype(float)

        references_table["read_counts_standard_score"] = (
            references_table["read_counts"] - references_table["read_counts"].mean()
        ) / references_table["read_counts"].std()

        references_table["read_counts_standard_score"] = (
            references_table["read_counts_standard_score"]
            - references_table["read_counts_standard_score"].min()
        ) / (
            references_table["read_counts_standard_score"].max()
            - references_table["read_counts_standard_score"].min()
        )

        return references_table

    def run_references_standard_score_contigs(
        self,
        references_table: pd.DataFrame,
    ) -> pd.DataFrame:
        # references = RawReference.objects.filter(run=run)

        # references_table = references_table_from_query(references)

        if references_table.shape[0] == 0:
            return pd.DataFrame(
                columns=list(references_table.columns)
                + ["contig_counts_standard_score"]
            )

        references_table["contig_counts"] = references_table["contig_counts"].astype(
            float
        )
        if max(references_table["contig_counts"]) == 0:
            references_table["contig_counts_standard_score"] = 1
            return references_table

        references_table["contig_counts_standard_score"] = (
            references_table["contig_counts"] - references_table["contig_counts"].mean()
        ) / references_table["contig_counts"].std()

        references_table["contig_counts_standard_score"] = (
            references_table["contig_counts_standard_score"]
            - references_table["contig_counts_standard_score"].min()
        ) / (
            references_table["contig_counts_standard_score"].max()
            - references_table["contig_counts_standard_score"].min()
        )

        return references_table

    def merge_standard_scores(self, table: pd.DataFrame):
        if table.shape[0] == 0:
            return pd.DataFrame(columns=list(table.columns) + ["standard_score"])
        table["standard_score"] = table[
            "read_counts_standard_score"
        ]  # + table["contig_counts_standard_score"]
        return table

    def run_references_standard_scores(self, table):
        table = self.run_references_standard_score_reads(table)

        table = self.run_references_standard_score_contigs(table)
        table = self.merge_standard_scores(table)
        return table

    def merge_ref_tables_use_standard_score(
        self,
        list_tables: List[pd.DataFrame],
    ) -> pd.DataFrame:
        joint_tables = [
            self.run_references_standard_scores(table) for table in list_tables
        ]

        joint_tables = pd.concat(joint_tables)
        # group tables: average read_counts_standard_score, sum counts, read_counts, contig_counts
        if joint_tables.shape[0] == 0:
            return pd.DataFrame(columns=list(joint_tables.columns))

        joint_tables["standard_score"] = joint_tables["standard_score"].astype(float)
        joint_tables["contig_counts"] = joint_tables["contig_counts"].astype(float)
        joint_tables["read_counts"] = joint_tables["read_counts"].astype(float)
        joint_tables["contig_counts_standard_score"] = joint_tables[
            "contig_counts_standard_score"
        ].astype(float)
        joint_tables["sort_rank"] = joint_tables["sort_rank"].astype(float)

        joint_tables = joint_tables.groupby(["taxid"]).agg(
            {
                "taxid": "first",
                "accid": "first",
                "description": "first",
                "counts_str": "first",
                "standard_score": "mean",
                "contig_counts_standard_score": "mean",
                "read_counts": "sum",
                "contig_counts": "sum",
                "sort_rank": "mean",
            }
        )

        joint_tables = joint_tables.rename(columns={"sort_rank": "ensemble_ranking"})

        #############################################
        proxy_rclass = self.reference_table_renamed(
            joint_tables, {"read_counts": "counts"}
        ).reset_index(drop=True)
        proxy_aclass = self.reference_table_renamed(
            joint_tables, {"contig_counts": "counts"}
        ).reset_index(drop=True)

        targets, _ = merge_classes(
            proxy_rclass, proxy_aclass, maxt=joint_tables.shape[0]
        )

        targets["global_ranking"] = range(1, targets.shape[0] + 1)

        def set_global_ranking_repeat_ranks(
            targets, rank_column="global_ranking", counts_column="counts"
        ):
            """
            Set the global ranking for repeated ranks
            """
            current_counts = None
            current_rank = 0
            for row in targets.iterrows():
                if current_counts != row[1][counts_column]:
                    current_rank += 1
                    current_counts = row[1][counts_column]

                targets.at[row[0], rank_column] = current_rank

            return targets

        targets = set_global_ranking_repeat_ranks(targets, rank_column="global_ranking")

        ####
        joint_tables = joint_tables.reset_index(drop=True)
        targets = targets.reset_index(drop=True)
        joint_tables["taxid"] = joint_tables["taxid"].astype(int)
        targets["taxid"] = targets["taxid"].astype(int)

        joint_tables = joint_tables.merge(
            targets[["taxid", "global_ranking"]], on=["taxid"], how="left"
        )
        ############################################# Reset the index
        joint_tables = joint_tables.reset_index(drop=True)

        joint_tables = joint_tables.sort_values("ensemble_ranking", ascending=True)

        joint_tables = joint_tables.reset_index(drop=True)

        return joint_tables

    def merge_ref_tables_use_ranking(
        self,
        list_tables: List[pd.DataFrame],
    ) -> pd.DataFrame:

        joint_tables = pd.concat(list_tables)
        # group tables: average read_counts_standard_score, sum counts, read_counts, contig_counts
        if joint_tables.shape[0] == 0:
            return pd.DataFrame(columns=list(joint_tables.columns))

        joint_tables["contig_counts"] = joint_tables["contig_counts"].astype(float)
        joint_tables["read_counts"] = joint_tables["read_counts"].astype(float)

        joint_tables = joint_tables.groupby(["taxid", "accid", "description"]).agg(
            {
                "taxid": "first",
                "accid": "first",
                "description": "first",
                "counts_str": "first",
                "read_counts": "sum",
                "contig_counts": "sum",
                "sort_rank": "mean",
            }
        )
        joint_tables["standard_score"] = 0
        joint_tables = joint_tables.rename(columns={"sort_rank": "ensemble_ranking"})

        proxy_rclass = self.reference_table_renamed(
            joint_tables, {"read_counts": "counts"}
        ).reset_index(drop=True)
        proxy_aclass = self.reference_table_renamed(
            joint_tables, {"contig_counts": "counts"}
        ).reset_index(drop=True)

        targets, _ = merge_classes(
            proxy_rclass, proxy_aclass, maxt=joint_tables.shape[0]
        )

        targets["global_ranking"] = range(1, targets.shape[0] + 1)

        def set_global_ranking_repeat_ranks(
            targets, rank_column="global_ranking", counts_column="counts"
        ):
            """
            Set the global ranking for repeated ranks
            """
            current_counts = None
            current_rank = 0
            for row in targets.iterrows():
                if current_counts != row[1][counts_column]:
                    current_rank += 1
                    current_counts = row[1][counts_column]

                targets.at[row[0], rank_column] = current_rank

            return targets

        targets = set_global_ranking_repeat_ranks(targets, rank_column="global_ranking")

        ####
        joint_tables = joint_tables.reset_index(drop=True)
        targets = targets.reset_index(drop=True)
        joint_tables["taxid"] = joint_tables["taxid"].astype(int)
        targets["taxid"] = targets["taxid"].astype(int)

        joint_tables = joint_tables.merge(
            targets[["taxid", "global_ranking"]], on=["taxid"], how="left"
        )
        ############################################# Reset the index

        joint_tables = joint_tables.sort_values("ensemble_ranking", ascending=True)

        joint_tables = joint_tables.reset_index(drop=True)

        return joint_tables

    def run_references_table(self, run: RunMain) -> pd.DataFrame:
        references = RawReference.objects.filter(run=run)

        references_table = self.references_table_from_query(references)

        return references_table

    def filter_runs(self):
        if self.sample_registered is None and self.project_registered is None:
            raise Exception("No sample or project registered")

        if self.sample_registered is None:
            sample_runs = RunMain.objects.filter(
                sample__project=self.project_registered
            )
        else:
            sample_runs = RunMain.objects.filter(sample=self.sample_registered)

        return sample_runs.exclude(
            run_type__in=[RunMain.RUN_TYPE_SCREENING, RunMain.RUN_TYPE_STORAGE]
        )

    def collect_references_all(self) -> QuerySet:
        sample_runs = self.filter_runs()

        references = RawReference.objects.filter(run__in=sample_runs)

        return references

    def sample_compound_refs_table(self) -> pd.DataFrame:

        compound_refs = RawReferenceCompoundModel.objects.filter(
            sample=self.sample_registered
        )

        compound_refs_table = pd.DataFrame(
            list(
                compound_refs.values(
                    "taxid",
                    "accid",
                    "description",
                    "ensemble_ranking",
                    "standard_score",
                )
            )
        )

        return compound_refs_table

    def sample_reference_tables(self, pipeline_only=False) -> pd.DataFrame:

        sample_runs = self.filter_runs()

        if pipeline_only:
            sample_runs = sample_runs.filter(run_type=RunMain.RUN_TYPE_PIPELINE)

        self.runs_found = sample_runs.count()

        run_references_tables = [self.run_references_table(run) for run in sample_runs]

        # register tables
        self.list_tables.extend(run_references_tables)
        #
        if len(self.list_tables):
            run_references_tables = self.merge_ref_tables()
            # replace nan with 0
            run_references_tables = run_references_tables.fillna(0)
            self.merged_table = run_references_tables
        else:
            return pd.DataFrame(
                columns=[
                    "read_counts",
                    "contig_counts",
                    "taxid",
                    "accid",
                    "description",
                    "standard_score",
                    "global_ranking",
                    "ensemble_ranking",
                ]
            )

    def compound_reference_update_ranks(self, compound_ref: RawReferenceCompound):
        """
        Update the standard score for a compound reference based on accid"""

        score = self.merged_table[self.merged_table.accid == compound_ref.accid]
        score = score.fillna(0)

        if score.shape[0] > 0:
            # compound_ref.standard_score = score.iloc[0]["standard_score"]
            compound_ref.standard_score = max(score["standard_score"])
            compound_ref.global_ranking = min(score["global_ranking"])
            compound_ref.ensemble_ranking = min(score["ensemble_ranking"])
            compound_ref.reads_counts = sum(score["read_counts"])
            compound_ref.contig_counts = sum(score["contig_counts"])

    def update_scores_compound_references(
        self, compount_refs: List[RawReferenceCompound]
    ):
        """
        Update the standard score for a list of compound references based on accid"""
        for compound_ref in compount_refs:
            self.compound_reference_update_ranks(compound_ref)

    def filter_reference_query_set(
        self, references: QuerySet, query_string: Optional[str] = ""
    ):
        """
        Filter a query set of references by a query string
        """
        if not query_string:
            return references.exclude(accid="-")

        references_select = references.filter(
            Q(description__icontains=query_string)
            | Q(accid__icontains=query_string)
            | Q(taxid__icontains=query_string)
        ).exclude(accid="-")

        return references_select

    def filter_reference_query_set_compound(
        self, references: QuerySet, query_string: Optional[str] = ""
    ):
        """
        Filter a query set of references by a query string
        """
        references_select = self.filter_reference_query_set(references, query_string)

        exclude_refs = []

        for ref in references_select:
            if RawReference.objects.filter(pk=ref.selected_mapped_pk).exists() is False:
                exclude_refs.append(ref.pk)

        references_select = references_select.exclude(pk__in=exclude_refs)

        return references_select

    def query_sample_compound_references_regressive(
        self, query_string: Optional[str] = None
    ) -> List[RawReferenceCompoundModel]:
        """
        Query compound references using sample, project or none, in that order. Filter by query string
        """

        if self.sample_registered is not None:
            query_set = RawReferenceCompoundModel.objects.filter(
                sample=self.sample_registered
            ).order_by("ensemble_ranking")
        elif self.project_registered is not None:
            query_set = RawReferenceCompoundModel.objects.filter(
                sample__project=self.project_registered
            ).order_by("ensemble_ranking")
        else:
            query_set = RawReferenceCompoundModel.objects.none()

        return self.filter_reference_query_set_compound(query_set, query_string)

    def query_sample_references(self, query_string: Optional[str] = "") -> QuerySet:

        if self.sample_registered is not None:

            query_set = (
                RawReference.objects.filter(
                    run__sample__pk=self.sample_registered.pk,
                )
                .exclude(
                    run__run_type__in=[
                        RunMain.RUN_TYPE_STORAGE,
                        RunMain.RUN_TYPE_SCREENING,
                    ],
                    accid="-",
                )
                .distinct("accid")
            )
        elif self.project_registered is not None:
            query_set = (
                RawReference.objects.filter(
                    run__sample__project__pk=self.project_registered.pk,
                )
                .exclude(
                    run__run_type__in=[
                        RunMain.RUN_TYPE_STORAGE,
                        RunMain.RUN_TYPE_SCREENING,
                    ],
                    accid="-",
                )
                .distinct("accid")
            )
        else:
            query_set = RawReference.objects.none()

        return self.filter_reference_query_set(query_set, query_string)

    def register_compound_references(self, compound_refs: List[RawReferenceCompound]):
        """
        Register a list of compound references in the database
        """

        for compound_ref in compound_refs:
            self.register_compound_reference(compound_ref)

    def register_compound_reference(self, compound_ref: RawReferenceCompound):
        """
        Register a compound reference in the database
        """

        try:
            compound_ref_model = RawReferenceCompoundModel.objects.get(
                accid=compound_ref.accid, sample__id=compound_ref.sample_id
            )

            compound_ref_model.standard_score = compound_ref.standard_score
            compound_ref_model.global_ranking = compound_ref.global_ranking
            compound_ref_model.ensemble_ranking = compound_ref.ensemble_ranking
            compound_ref_model.read_counts = compound_ref.reads_counts
            compound_ref_model.contig_counts = compound_ref.contig_counts
            compound_ref_model.manual_insert = compound_ref.manual_insert
            compound_ref_model.mapped_final_report = compound_ref.mapped_final_report
            compound_ref_model.mapped_raw_reference = compound_ref.mapped_raw_reference
            compound_ref_model.selected_mapped_pk = compound_ref.selected_mapped_pk
            compound_ref_model.run_count = compound_ref.run_count
            compound_ref_model.save()

        except RawReferenceCompoundModel.DoesNotExist:
            sample = PIProject_Sample.objects.get(pk=compound_ref.sample_id)

            description_short = compound_ref.description[:200]
            compound_ref_model = RawReferenceCompoundModel(
                taxid=compound_ref.taxid,
                description=description_short,
                accid=compound_ref.accid,
                sample=sample,
                standard_score=compound_ref.standard_score,
                global_ranking=compound_ref.global_ranking,
                ensemble_ranking=compound_ref.ensemble_ranking,
                read_counts=compound_ref.reads_counts,
                contig_counts = compound_ref.contig_counts,
                manual_insert=compound_ref.manual_insert,
                mapped_final_report=compound_ref.mapped_final_report,
                mapped_raw_reference=compound_ref.mapped_raw_reference,
                selected_mapped_pk=compound_ref.selected_mapped_pk,
                run_count=compound_ref.run_count,
            )
            compound_ref_model.save()

            # for run in compound_ref.runs:
            #    compound_ref_model.runs.add(run)
            compound_ref_model.runs.add(*compound_ref.runs)

            refs = RawReference.objects.filter(pk__in=compound_ref.family)

            ## add family
            compound_ref_model.family.add(*refs)

            # for ref_pk in compound_ref.family:
            #    ref = RawReference.objects.get(pk=ref_pk)
            #    compound_ref_model.family.add(ref)

    def get_classification_runs(self):

        if self.sample_registered is not None:
            classification_runs = RunMain.objects.filter(
                sample=self.sample_registered, run_type=RunMain.RUN_TYPE_PIPELINE
            )

        elif self.project_registered is not None:

            classification_runs = RunMain.objects.filter(
                sample__project=self.project_registered,
                run_type=RunMain.RUN_TYPE_PIPELINE,
            )

        else:
            classification_runs = RunMain.objects.none()

        return classification_runs

    def create_compound(self, raw_references: List[RawReference]):

        raw_reference_compound = [
            RawReferenceCompound(raw_reference) for raw_reference in raw_references
        ]

        _ = self.sample_reference_tables(pipeline_only=True)

        self.update_scores_compound_references(raw_reference_compound)
        self.register_compound_references(raw_reference_compound)

    def retrieve_compound_references(
        self, query_string: Optional[str] = None
    ) -> QuerySet:
        """
        Retrieve compound references for a sample, query, or create them if they do not exist
        """
        compound_refs = self.query_sample_compound_references_regressive(query_string)

        if compound_refs.exists():

            return compound_refs

        compound_refs = self.create_compound_references(query_string=query_string)

        return compound_refs

    def create_compound_references(self, query_string: Optional[str] = None):
        """
        Create compound references for a sample_name, query_string):

        Returns a list of references that match the query string.
        :param query_string:
        :return:

        """
        try:
            references = self.query_sample_references(query_string)
        except Exception as e:
            print(e)

        if references.exists():
            self.create_compound(references)

            compound_refs = self.query_sample_compound_references_regressive(
                query_string
            )

        else:
            compound_refs = RawReferenceCompoundModel.objects.none()

        return compound_refs

    def reference_table_renamed(self, merged_table, rename_dict: dict):
        proxy_ref = merged_table.copy()

        for key, value in rename_dict.items():
            if key in proxy_ref.columns:
                if value in proxy_ref.columns:
                    # remove the column if it exists
                    proxy_ref = proxy_ref.drop(columns=[value])

                proxy_ref = proxy_ref.rename(columns={key: value})

        # proxy_ref = proxy_ref.rename(columns=rename_dict)

        proxy_ref["taxid"] = proxy_ref["taxid"].astype(int)
        proxy_ref["counts"] = proxy_ref["counts"].astype(float).astype(int)
        proxy_ref = proxy_ref[proxy_ref["counts"] > 0]
        proxy_ref = proxy_ref[proxy_ref["taxid"] > 0]
        proxy_ref = proxy_ref[proxy_ref["description"] != "-"]
        proxy_ref = proxy_ref[proxy_ref["accid"] != "-"]

        return proxy_ref

    def merge_ref_tables(self):
        run_references_tables = self.merge_ref_tables_use_ranking(self.list_tables)

        run_references_tables = run_references_tables[run_references_tables.taxid != 0]

        return run_references_tables

    @staticmethod
    def simplify_by_description(df: pd.DataFrame):
        if "description" not in df.columns:
            return df

        df["description_first"] = df["description"].str.split(" ").str[0]

        df = df.sort_values("standard_score", ascending=False)
        df = df.drop_duplicates(subset=["description_first"], keep="first")

        df.drop(columns=["description_first"], inplace=True)

        return df
        return run_references_tables

    @staticmethod
    def simplify_by_description(df: pd.DataFrame):
        if "description" not in df.columns:
            return df

        df["description_first"] = df["description"].str.split(" ").str[0]

        df = df.sort_values("standard_score", ascending=False)
        df = df.drop_duplicates(subset=["description_first"], keep="first")

        df.drop(columns=["description_first"], inplace=True)

        return df
