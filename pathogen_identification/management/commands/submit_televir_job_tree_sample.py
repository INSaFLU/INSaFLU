import os

from django.contrib.auth.models import User
from django.core.management.base import BaseCommand

from managing_files.models import ProcessControler
from pathogen_identification.models import (PIProject_Sample, Projects,
                                            RunBatch, SoftwareTree)
from pathogen_identification.utilities.tree_deployment import (
    Tree_Progress, TreeProgressGraph)
from pathogen_identification.utilities.utilities_pipeline import (
    SoftwareTreeUtils, Utils_Manager)
from pathogen_identification.utilities.utilities_views import (
    RawReferenceUtils, set_control_reports)
from utils.process_SGE import ProcessSched


class Command(BaseCommand):
    help = "deploy run"

    def add_arguments(self, parser):
        parser.add_argument(
            "--user_id",
            type=int,
            help="user deploying the run (pk)",
        )

        parser.add_argument(
            "--batch_id",
            type=int,
            help="project to be run (pk)",
        )

        parser.add_argument(
            "--sample_id",
            type=int,
            help="televir sample to be run (pk)",
        )

        parser.add_argument(
            "-o",
            "--outdir",
            type=str,
            help="output directory",
        )

    def handle(self, *args, **options):
        ###
        # SETUP
        process_controler = ProcessControler()
        process_SGE = ProcessSched()
        user = User.objects.get(pk=options["user_id"])
        run_batch = RunBatch.objects.get(pk=options["batch_id"])
        output_directory = options["outdir"]

        if os.path.exists(output_directory) == False:
            os.makedirs(output_directory)

        samples = PIProject_Sample.objects.filter(
            is_deleted=False, pk=options["sample_id"]
        )

        sample = samples.first()
        project = sample.project

        # PROCESS CONTROLER

        process_SGE.set_process_controler(
            user,
            process_controler.get_name_televir_project_sample(
                batch_pk=run_batch.pk, sample_pk=sample.pk
            ),
            ProcessControler.FLAG_RUNNING,
        )

        process = ProcessControler.objects.filter(
            owner__id=user.pk,
            name=process_controler.get_name_televir_project_sample(
                batch_pk=run_batch.pk, sample_pk=sample.pk
            ),
        )

        if process.exists():
            process = process.first()

            print(f"Process {process.pk} has been submitted")

        else:
            print("Process does not exist")

        # UTILITIES
        utils = Utils_Manager()
        software_utils = SoftwareTreeUtils(user, project)
        ####
        try:

            if software_utils.project is None:
                raise Exception("Project tree not found")
            
            available_path_nodes = run_batch.nodes.all()
            available_path_nodes = {leaf.pk: leaf for leaf in available_path_nodes}

            matched_paths = {
                leaf_index: leaf for leaf_index, leaf in available_path_nodes.items() if utils.parameter_util.check_ParameterSet_available_to_run(
                    sample=sample, leaf=leaf, project=project
                ) == True
            }

            trees = list(set(leaf.software_tree for leaf in matched_paths.values()))
            software_tree_matched_paths = {
                stree: {
                    leaf_index: leaf for leaf_index, leaf in matched_paths.items() if leaf.software_tree == stree
                }
                for stree in trees
            }
            for software_tree, matched_leaves in software_tree_matched_paths.items():
                # SUBMISSION
                pipeline_tree = software_utils.software_pipeline_tree(software_tree)
                leaves = [pipeline_tree.match_node_to_index(node) for node in matched_leaves.values()]

                module_tree = utils.module_tree(pipeline_tree, leaves)
                
                for project_sample in samples:
                    if project_sample.is_deleted:
                        continue
                    if len(matched_paths) > 0:
                        graph_progress = TreeProgressGraph(project_sample)

                        deployment_tree = Tree_Progress(
                            module_tree, project_sample, project, output_directory=output_directory
                        )

                        try:

                            graph_progress.generate_graph()

                            deployment_tree.cycle_process()

                            graph_progress.generate_graph()

                            reference_utils = RawReferenceUtils(project_sample)
                            _ = reference_utils.create_compound_references()

                            set_control_reports(project.pk)

                            _ = process_SGE.set_submit_televir_sort_pisample_reports(
                                user=user,
                                pisample_pk=project_sample.pk,
                            )
                        except Exception as e:
                            print(e)
                            process_SGE.set_process_controler(
                                user,
                                process_controler.get_name_televir_project_sample(
                                    batch_pk=run_batch.pk, sample_pk=project_sample.pk
                                ),
                                ProcessControler.FLAG_ERROR,
                            )
                            reference_utils = RawReferenceUtils(project_sample)
                            _ = reference_utils.create_compound_references()
                            deployment_tree.register_failed_leaves()

                            raise e

                        break

                process_SGE.set_process_controler(
                    user,
                    process_controler.get_name_televir_project_sample(
                        batch_pk=run_batch.pk, sample_pk=sample.pk
                    ),
                    ProcessControler.FLAG_FINISHED,
                )

        except Exception as e:
            print(e)
            process_SGE.set_process_controler(
                user,
                process_controler.get_name_televir_project_sample(
                        batch_pk=run_batch.pk, sample_pk=sample.pk
                ),
                ProcessControler.FLAG_ERROR,
            )
            reference_utils = RawReferenceUtils(sample)
            _ = reference_utils.create_compound_references()

            raise e
