import os
from datetime import date
from typing import Dict, List

from django.contrib.auth.models import User
from django.core.management.base import BaseCommand

from managing_files.models import ProcessControler
from pathogen_identification.constants_settings import ConstantsSettings
from pathogen_identification.deployment_main import Run_Main_from_Leaf
from pathogen_identification.models import (ParameterSet, PIProject_Sample,
                                            RunMain, SoftwareTree,
                                            SoftwareTreeNode)
from pathogen_identification.utilities.tree_deployment import TreeProgressGraph
from pathogen_identification.utilities.utilities_pipeline import Utils_Manager
from pathogen_identification.utilities.utilities_views import (
    RawReferenceUtils, set_control_reports)
from utils.process_SGE import ProcessSched


class Sample_Staging:
    """
    Class to stage samples for a project
    """

    def __init__(self, sample: PIProject_Sample):
        self.sample = sample
        self.is_deleted = self.sample.is_deleted


class Command(BaseCommand):
    help = "deploy run"

    def add_arguments(self, parser):
        parser.add_argument(
            "--user_id",
            type=int,
            help="user deploying the run (pk)",
        )

        parser.add_argument(
            "--sample_id",
            type=int,
            help="televir sample to be run (pk)",
        )

        parser.add_argument(
            "--leaf_id",
            type=int,
            help="televir leaf to be run on sample (pk)",
        )

        parser.add_argument(
            "--combined_analysis",
            action="store_true",
            help="run combined analysis",
            default=False,
        )

        parser.add_argument(
            "--mapping_request",
            action="store_true",
            help="run mapping only",
            default=False,
        )

        parser.add_argument(
            "--mapping_run_id",
            type=int,
            help="mapping run to be used (pk)",
            required=False,
        )

        parser.add_argument(
            "-o",
            "--outdir",
            type=str,
            help="output directory",
        )

    def handle(self, *args, **options):
        ###
        #### SETUP

        user = User.objects.get(pk=options["user_id"])
        target_sample = PIProject_Sample.objects.get(pk=options["sample_id"])
        project = target_sample.project

        leaf_index = options["leaf_id"]
        combined_analysis = options["combined_analysis"]
        mapping_request = options["mapping_request"]
        mapping_run_pk = options["mapping_run_id"]

        if mapping_request:
            if mapping_run_pk is None:
                raise Exception("mapping_run_id is required for mapping request")

        matched_path_node = SoftwareTreeNode.objects.get(pk=leaf_index)

        ### PROCESS CONTROLER
        process_controler = ProcessControler()
        process_SGE = ProcessSched()

        process_SGE.set_process_controler(
            user,
            process_controler.get_name_televir_sample_mapping(
                sample_pk=target_sample.pk,
                leaf_pk=matched_path_node.pk,
            ),
            ProcessControler.FLAG_RUNNING,
        )

        ### UTILITIES
        utils = Utils_Manager()

        pipeline_tree_index = matched_path_node.software_tree.pk #local_tree.software_tree_pk
        pipeline_tree_query = SoftwareTree.objects.get(pk=pipeline_tree_index)

        ### MANAGEMENT
        submission_dict: Dict[PIProject_Sample, List[Run_Main_from_Leaf]] = {
            target_sample: []
        }

        was_run_killed = utils.parameter_util.check_ParameterSet_killed(
            sample=target_sample, leaf=matched_path_node, project=project
        )

        #### Deployment RUn

        mapping_run = RunMain.objects.get(pk=mapping_run_pk)

        ### SUBMISSION
        try:
            if was_run_killed:
                utils.parameter_util.parameterset_update_status(
                    sample=target_sample,
                    leaf=matched_path_node,
                    project=project,
                    status=ParameterSet.STATUS_NOT_STARTED,
                )

            ### to remove condition for production
            elif mapping_run.status not in [
                RunMain.STATUS_FINISHED,
                # RunMain.STATUS_ERROR,
            ]:
                run = Run_Main_from_Leaf(
                    user=user,
                    input_data=target_sample,
                    project=project,
                    pipeline_leaf=matched_path_node,
                    pipeline_tree=pipeline_tree_query,
                    odir=options["outdir"],
                    threads=ConstantsSettings.DEPLOYMENT_THREADS,
                    combined_analysis=combined_analysis,
                    mapping_request=mapping_request,
                    run_pk=mapping_run_pk,
                )

                run.is_available = True
                run.set_to_queued()

                submission_dict[target_sample].append(run)

                for sample, runs in submission_dict.items():
                    for run in runs:
                        run.Submit()
                # graph_progress.generate_graph()

            reference_utils = RawReferenceUtils(target_sample)
            _ = reference_utils.create_compound_references()
            set_control_reports(project.pk)

            _ = process_SGE.set_submit_televir_sort_pisample_reports(
                user=user,
                pisample_pk=target_sample.pk,
            )

            process_SGE.set_process_controler(
                user,
                process_controler.get_name_televir_sample_mapping(
                    sample_pk=target_sample.pk,
                    leaf_pk=matched_path_node.pk,
                ),
                ProcessControler.FLAG_FINISHED,
            )

        except Exception as e:
            print(e)
            from pathogen_identification.models import RawReference

            ### Update RawReference status to fail
            references = RawReference.objects.filter(run = mapping_run)
            for reference in references:
                reference.update_raw_reference_status_fail()

            ### Update ParameterSet status to fail
            parameter_set = ParameterSet.objects.filter(
                sample=target_sample,
                leaf=matched_path_node,
                project=project,
            ).first()
            if parameter_set is not None:
                parameter_set.status = ParameterSet.STATUS_ERROR
                parameter_set.save()
            

            ### Update RunMain status to fail
            mapping_run.status = RunMain.STATUS_ERROR
            mapping_run.save()

            ### Update ProcessControler status to fail
            process_SGE.set_process_controler(
                user,
                process_controler.get_name_televir_sample_mapping(
                    sample_pk=target_sample.pk,
                    leaf_pk=matched_path_node.pk,
                ),
                ProcessControler.FLAG_ERROR,
            )

            ### Create compound references for the sample for what was generated before the error
            reference_utils = RawReferenceUtils(target_sample)
            _ = reference_utils.create_compound_references()

            raise e
