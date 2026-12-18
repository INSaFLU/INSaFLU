import datetime
import os
import sys
from ast import Param
from typing import Optional, Tuple

from django.contrib.auth.models import User
from django.core.files import File
from django.db import IntegrityError, transaction

from pathogen_identification.models import (QC_REPORT, ClassifierOutput,
                                            ClassifierOutputFile,
                                            ContigClassification, FinalReport,
                                            ParameterSet, PIProject_Sample,
                                            Projects, RawReference,
                                            RawReferenceCompoundModel,
                                            ReadClassification,
                                            ReferenceContigs,
                                            ReferenceMap_Main, RunAssembly,
                                            RunDetail, RunIndex, RunMain,
                                            RunReadsRegister, RunRemapMain)
from pathogen_identification.modules.object_classes import Sample_runClass
from pathogen_identification.modules.remap_class import Mapping_Instance
from pathogen_identification.modules.run_main import (RunEngine_class,
                                                      RunMainTree_class)

#from pathogen_identification.utilities.update_DBs import (Update_Run_QC,
#                                                          get_run_parents)


####################################################################################################################
####################################################################################################################



def get_run_parents(run_class: RunMainTree_class, parameter_set: ParameterSet) -> tuple:
    """get run parents for run_class. Update run_class.run_data."""
    user = run_class.owner
    project = Projects.objects.get(
        name=run_class.project_name, owner=user, is_deleted=False
    )

    if run_class.run_type == run_class.RUN_TYPE_COMBINED_MAPPING:
        run_type = RunMain.RUN_TYPE_COMBINED_MAPPING
    elif run_class.run_type == run_class.RUN_TYPE_SCREENING:
        run_type = RunMain.RUN_TYPE_SCREENING
    else:
        run_type = RunMain.RUN_TYPE_PIPELINE

    sample = run_class.sample_registered

    try:
        if run_class.run_pk is not None:
            runmain = RunMain.objects.get(
                pk=run_class.run_pk,
            )
        else:
            runmain = RunMain.objects.get(
                sample=sample,
                parameter_set=parameter_set,
                project=project,
                run_type=run_type
            )

    except RunMain.DoesNotExist:

        return None, None, None

    return sample, runmain, project



def Update_Run_QC(run_class: RunMainTree_class, parameter_set: ParameterSet):

    from pathogen_identification.models import TelevirRunQC, TelevirRunQcStack

    sample, runmain, _ = get_run_parents(run_class, parameter_set)

    if sample is None or runmain is None:
        return
    

    qc_stack, created = TelevirRunQcStack.objects.get_or_create(run=runmain)

    if len(run_class.preprocess_method.software_list) == 0:
        return
    
    input_reads = int(run_class.preprocess_method.software_list[0].reads_before_processing)
    output_reads = int(run_class.preprocess_method.software_list[-1].reads_after_processing)
    output_reads_percent = 0 if input_reads == 0 else output_reads / input_reads * 100

    qc_stack.input_reads = input_reads
    qc_stack.output_reads = output_reads
    qc_stack.output_reads_percent = output_reads_percent
    qc_stack.performed = True

    for method in run_class.preprocess_method.software_list:
        try:
            RunQC = TelevirRunQC.objects.get(
                run=runmain,
                method=method.name,
                args=method.args,
            )
        except TelevirRunQC.DoesNotExist:
            RunQC = TelevirRunQC(
                run=runmain,
                performed=True,
                method=method.name,
                args=method.args,
                input_reads=f"{method.reads_before_processing:,}",
                output_reads=f"{method.reads_after_processing:,}",
                output_reads_percent=str(
                    0 if method.reads_before_processing == 0 else method.reads_after_processing / method.reads_before_processing * 100
                ),
            )
            RunQC.save()

            qc_stack.qc_reports.add(RunQC)
    
    qc_stack.save()


def Update_project(project_directory_path, user: str = "admin"):
    """Updates the project"""
    project_directory_path = os.path.dirname(project_directory_path)
    project_name = os.path.basename(project_directory_path)

    try:
        user = User.objects.get(username=user)
    except User.DoesNotExist:
        print("User does not exist")
        sys.exit(1)

    try:
        project = Projects.objects.get(
            name=project_name, created_by=user, is_deleted=False
        )

    except Projects.DoesNotExist:
        print("project_name: ", project_name)
        project = Projects(
            name=project_name,
            full_path=project_directory_path,
            created_by=user,
        )
        project.save()


def Update_sample(sample_class: Sample_runClass):
    """update sample_class.
    :param sample_class:
    :return: None
    """
    user = User.objects.get(username=sample_class.user_name)
    project = Projects.objects.get(
        name=sample_class.project_name, owner=user, is_deleted=False
    )

    try:
        sample = PIProject_Sample.objects.get(
            name=sample_class.sample_name,
            project=project,
        )

    except PIProject_Sample.DoesNotExist:
        #
        project = Projects.objects.get(
            name=sample_class.project_name,
            owner=user,
            is_deleted=False,
        )

        sample = PIProject_Sample(
            project=project,
            name_extended=sample_class.sample_name,
            name=os.path.splitext(sample_class.sample_name)[0],
            technology=sample_class.technology,
            type=sample_class.type,  # SE or PE
            combinations=sample_class.combinations,
            input=sample_class.input,  # input files,
            report="report",
        )
        sample.save()


def Update_QC_report(sample_class: Sample_runClass, parameter_set: ParameterSet):
    """
    Update QC data for sample_class.

    :param sample_class:
    :return: None
    """
    user = User.objects.get(username=sample_class.user_name)
    project = Projects.objects.get(
        name=sample_class.project_name, owner=user, is_deleted=False
    )

    sample = PIProject_Sample.objects.get(
        project=project, name=sample_class.sample_name
    )

    try:
        qc_report = QC_REPORT.objects.get(sample=sample, report_source=QC_REPORT.RAW)
    except QC_REPORT.DoesNotExist:
        qc_report = QC_REPORT(
            sample=sample,
            report_source=QC_REPORT.RAW,
            QC_report=sample_class.input_fastqc_report,
        )
        qc_report.save()

    try:
        qc_report = QC_REPORT.objects.get(
            sample=sample, report_source=QC_REPORT.PROCESSED
        )
    except QC_REPORT.DoesNotExist:
        qc_report = QC_REPORT(
            sample=sample,
            report_source=QC_REPORT.PROCESSED,
            QC_report=sample_class.processed_fastqc_report,
        )
        qc_report.save()


@transaction.atomic
def Update_RunMain_Initial(run_class: RunMainTree_class, parameter_set: ParameterSet) -> Tuple[bool, None | RunMain]:
    """get run data
    Update ALL run TABLES:
    - RunMain,
    :param sample_class:
    :return: run_data
    """

    print("########### UPDATING RUN TABLES FOR SAMPLE: ", run_class.sample_name, " ##############")
    print("# run pk is: ", run_class.run_pk)

    try:
        with transaction.atomic():
            print("run type is: ", run_class.run_type)
            if run_class.run_type in [
                run_class.RUN_TYPE_MAPPING_REQUEST,
                run_class.RUN_TYPE_SCREENING,
                run_class.RUN_TYPE_COMBINED_MAPPING,
                run_class.RUN_TYPE_PANEL_MAPPING,
            ]:
                run_main = Update_RunMain_noCheck(run_class, parameter_set)
            else:
                run_main = Update_RunMain(run_class, parameter_set)
        print(f"##############  Successfully run {run_main.pk} for sample {run_class.sample_name} ##############")

        return True, run_main

    except Exception as e:
        import traceback
        traceback.print_exc()
        print(e)
        print(f"failed to update sample {run_class.sample_name}")
        return False, None


@transaction.atomic
def Update_RunMain_Secondary(run_class: RunMainTree_class, parameter_set: ParameterSet):
    """get run data
    Update ALL run TABLES:
    - RunMain,

    :param sample_class:
    :return: run_data
    """

    try:
        with transaction.atomic():
            Update_RunMain_noCheck(run_class, parameter_set)
            Update_Run_Detail_noCheck(run_class, parameter_set)
            Update_Run_QC(run_class, parameter_set)
        return True

    except IntegrityError as e:
        import traceback
        traceback.print_exc()
        print(f"failed to update sample {run_class.sample_name}")
        return False


@transaction.atomic
def Update_Assembly(run_class: RunMainTree_class, parameter_set: ParameterSet):
    """get run data
    Update TABLES:
    - RunMain,
    - RunAssembly,

    :param sample_class:
    :return: run_data
    """

    try:
        with transaction.atomic():
            Update_RunMain_noCheck(run_class, parameter_set)
            Update_Run_Assembly(run_class, parameter_set)

        return True

    except IntegrityError as e:
        import traceback
        traceback.print_exc()
        print(f"failed to update sample {run_class.sample_name}")
        return False


@transaction.atomic
def Update_Classification(
    run_class: RunMainTree_class, parameter_set: ParameterSet, tag="secondary"
):
    """get run data
    Update TABLES:
    - RunMain,
    - ReadClassification,
    - ContigClassification,

    :param sample_class:
    :return: run_data
    """

    try:
        with transaction.atomic():
            Update_RunMain_noCheck(run_class, parameter_set, tag=tag)
            Update_Run_Detail_noCheck(run_class, parameter_set)
            Update_Run_Classification(run_class, parameter_set)

        return True

    except IntegrityError as e:
        print(f"failed to update sample {run_class.sample_name}")
        return False


def Update_Metagenomics_Classification(
    run_class: RunMainTree_class, parameter_set: ParameterSet
):

    sample, runmain, _ = get_run_parents(run_class, parameter_set)

    read_classification = run_class.read_classification_drone.classification_report
    map_targets = run_class.metadata_tool.remap_targets

    for target in map_targets:

        try:
            screening_count = read_classification[
                read_classification.acc == target.accid
            ]

            if len(screening_count) > 0:
                screening_count = screening_count[
                    screening_count.acc == target.accid
                ].shape[0]
            else:
                screening_count = 0

            compound_ref = RawReferenceCompoundModel.objects.get(
                taxid=target.taxid,
                accid=target.accid,
                sample=sample,
            )
            compound_ref.screening_count = screening_count
            compound_ref.save()

        except RawReferenceCompoundModel.DoesNotExist:
            pass


@transaction.atomic
def Update_Metagenomics(
    run_class: RunMainTree_class, parameter_set: ParameterSet, tag="secondary"
):
    """get run data
    Update TABLES:
    - RunMain,
    - ReadClassification,
    - ContigClassification,

    :param sample_class:
    :return: run_data
    """

    try:
        with transaction.atomic():
            Update_RunMain_noCheck(run_class, parameter_set, tag=tag)
            Update_Run_Detail_noCheck(run_class, parameter_set)
            Update_Metagenomics_Classification(run_class, parameter_set)

        return True

    except IntegrityError as e:
        import traceback
        traceback.print_exc()
        print(f"failed to update sample {run_class.sample_name}")
        return False



@transaction.atomic
def Update_Remap(run_class: RunMainTree_class, parameter_set: ParameterSet):
    """get run data
    Update TABLES:
    - RunMain,
    - RunRemapMain,

    :param sample_class:
    :return: run_data
    """

    sample, runmain, _ = get_run_parents(run_class, parameter_set)

    try:
        with transaction.atomic():
            Update_RemapMain(run_class, runmain, sample, parameter_set)
            Update_FinalReport(run_class, runmain, sample)
            Update_Targets(run_class, runmain)
            Update_RefMap_DB(run_class, parameter_set)
            Update_Run_Detail_noCheck(run_class, parameter_set)
            Update_RunMain_noCheck(run_class, parameter_set, tag="finished")
        return True

    except IntegrityError as e:
        import traceback
        traceback.print_exc()
        print(f"failed to update sample {run_class.sample_name}")
        return False


def retrieve_number_of_runs(project_name, sample_name, username):
    """
    retrieve number of runs for a given project.

    :param run_class:
    :return: number of runs
    """

    user = User.objects.get(username=username)

    try:
        project = Projects.objects.get(name=project_name, owner=user, is_deleted=False)
    except Projects.DoesNotExist:
        print(f"project {project_name} does not exist")
        return 0

    try:
        sample = PIProject_Sample.objects.get(name=sample_name, project=project)
    except PIProject_Sample.DoesNotExist:
        return 0

    return RunMain.objects.filter(project=project, sample=sample).count() + 1


def RunIndex_Update_Retrieve_Key(project_name, sample_name):
    run_index = retrieve_number_of_runs(project_name, sample_name)

    new_name = f"run_{run_index}"

    project = Projects.objects.get(name=project_name, is_deleted=False)
    sample = PIProject_Sample.objects.get(
        name=sample_name,
        project__name=project_name,
    )

    try:
        run_index = RunIndex.objects.get(
            project=project, sample=sample, name=new_name
        )  # check if run_index already exists
    except RunIndex.DoesNotExist:
        run_index = RunIndex(project=project, sample=sample, name=new_name)
        run_index.save()

    return new_name


def Update_RunMain(run_class: RunMainTree_class, parameter_set: ParameterSet) -> RunMain:
    """update run data for run_class. Update run_class.run_data.

    :param run_class:
    :return: run_data
    """
    user = run_class.owner
    project = Projects.objects.get(
        name=run_class.project_name, owner=user, is_deleted=False
    )

    sample = run_class.sample_registered

    reads_after_processing = run_class.sample.reads_after_processing

    if run_class.sample.reads_before_processing > 0:
        reads_proc_percent = (
            reads_after_processing / run_class.sample.reads_before_processing
        ) * 100

    else:
        reads_proc_percent = 0

    enrichment_method = run_class.enrichment_drone.classifier_method.name
    enrichment = run_class.enrichment_drone.deployed

    host_depletion_method = run_class.depletion_drone.classifier_method.name
    host_depletion = run_class.depletion_drone.deployed
    if run_class.run_type == run_class.RUN_TYPE_COMBINED_MAPPING:
        run_type = RunMain.RUN_TYPE_COMBINED_MAPPING
    elif run_class.run_type == run_class.RUN_TYPE_SCREENING:
        run_type = RunMain.RUN_TYPE_SCREENING
    else:
        run_type = RunMain.RUN_TYPE_PIPELINE

    try:
        if run_class.run_pk is not None:
            runmain = RunMain.objects.get(
                pk=run_class.run_pk,
            )
        else:
            runmain = RunMain.objects.get(
                project__name=run_class.sample.project_name,
                #suprun=run_class.suprun,
                sample=sample,
                #name=run_class.prefix,
                parameter_set=parameter_set,
                run_type=run_type,
            )
    except RunMain.DoesNotExist:
        runmain = RunMain(
            parameter_set=parameter_set,
            suprun=run_class.suprun,
            project=project,
            sample=sample,
            name=run_class.prefix,
            params_file_path=run_class.params_file_path,
            processed_reads_r1=run_class.sample.r1.current,
            processed_reads_r2=run_class.sample.r2.current,
            assembly_performed=run_class.assembly_drone.assembly_exists,
            assembly_method=run_class.assembly_drone.assembly_method.name,
            reads_after_processing=f"{reads_after_processing:,}",
            reads_proc_percent=round(reads_proc_percent, 2),
            host_depletion=host_depletion_method,
            host_depletion_performed=host_depletion,
            host_depletion_args=run_class.depletion_drone.classifier_method.args,
            host_depletion_db=run_class.depletion_drone.classifier_method.db_name,
            enrichment_performed=enrichment,
            enrichment=enrichment_method,
            enrichment_args=run_class.enrichment_drone.classifier_method.args,
            enrichment_db=run_class.enrichment_drone.classifier_method.db_name,
            assembly_max=f"{run_class.assembly_drone.contig_summary['contig_length'].max():,}",
            remap=run_class.remapping_method.name,
            remap_args=run_class.remapping_method.args,
            read_classification=run_class.read_classification_drone.classifier_method.name,
            contig_classification=run_class.contig_classification_drone.classifier_method.name,
            runtime=f"{run_class.exec_time / 60:.2f} m",
            report="initial",
            last_modified=str(datetime.datetime.now()),
            # static_dir=run_class.static_dir,
        )
        
        run_class.run_pk = runmain.pk
        runmain.save()

    try:
        run_read_register = RunReadsRegister.objects.get(run=runmain)
        run_read_register.qc_reads_r1 = run_class.sample.r1.clean_filepath
        run_read_register.qc_reads_r2 = run_class.sample.r2.clean_filepath
        run_read_register.enriched_reads_r1 = run_class.sample.r1.enriched
        run_read_register.enriched_reads_r2 = run_class.sample.r2.enriched
        run_read_register.enriched_excluded_reads_r1 = run_class.sample.r1.enriched_excluded
        run_read_register.enriched_excluded_reads_r2 = run_class.sample.r2.enriched_excluded
        run_read_register.depleted_reads_r1 = run_class.sample.r1.depleted
        run_read_register.depleted_reads_r2 = run_class.sample.r2.depleted
        run_read_register.depleted_excluded_reads_r1 = run_class.sample.r1.depleted_excluded
        run_read_register.depleted_excluded_reads_r2 = run_class.sample.r2.depleted_excluded
        run_read_register.save()

    except RunReadsRegister.DoesNotExist:
        run_read_register = RunReadsRegister(
            run=runmain,
            qc_reads_r1=run_class.sample.r1.clean_filepath,
            qc_reads_r2=run_class.sample.r2.clean_filepath,
            enriched_reads_r1=run_class.sample.r1.enriched,
            enriched_reads_r2=run_class.sample.r2.enriched,
            enriched_excluded_reads_r1=run_class.sample.r1.enriched_excluded,
            enriched_excluded_reads_r2=run_class.sample.r2.enriched_excluded,
            depleted_reads_r1=run_class.sample.r1.depleted,
            depleted_reads_r2=run_class.sample.r2.depleted,
            depleted_excluded_reads_r1=run_class.sample.r1.depleted_excluded,
            depleted_excluded_reads_r2=run_class.sample.r2.depleted_excluded,
        )

        run_read_register.save()
    
    return runmain


def Sample_update_combinations(run_class: RunMainTree_class):
    user = run_class.owner
    project = Projects.objects.get(
        name=run_class.project_name, owner=user, is_deleted=False
    )

    sample = PIProject_Sample.objects.get(
        project=project,
        name=run_class.sample.sample_name,
    )

    sample.combinations = sample.combinations + 1

    sample.save()


def get_run_parents_and_reads(run_class: RunMainTree_class, parameter_set: ParameterSet) -> Tuple[Optional[PIProject_Sample], Optional[RunMain], Optional[Projects], Optional[RunReadsRegister]]:

    sample, runmain, project = get_run_parents(run_class, parameter_set)

    if sample is None or runmain is None:
        return None, None, None, None

    try:
        run_read_register = RunReadsRegister.objects.get(run=runmain)
    except RunReadsRegister.DoesNotExist:
        return sample, runmain, project, None

    return sample, runmain, project, run_read_register


def Update_RunMain_noCheck(
    run_class: RunMainTree_class, parameter_set: ParameterSet, tag="secondary"
) -> Optional[RunMain]:
    """update run data for run_class. Update run_class.run_data.

    :param run_class:
    :return: None
    """
    sample, runmain, project, run_read_register = get_run_parents_and_reads(
        run_class, parameter_set
    )

    if sample is None or runmain is None:
        return None

    reads_after_processing = run_class.sample.reads_after_processing

    if run_class.sample.reads_before_processing > 0:
        reads_proc_percent = (
            reads_after_processing / run_class.sample.reads_before_processing
        ) * 100

    else:
        reads_proc_percent = 0

    enrichment_method = run_class.enrichment_drone.classifier_method.name
    enrichment = run_class.enrichment_drone.deployed

    host_depletion_method = run_class.depletion_drone.classifier_method.name
    host_depletion = run_class.depletion_drone.deployed

    assembly_exists = run_class.assembly_drone.assembly_exists if run_class.assembly_drone is not None else False
    reads_proc_percent = 0 if run_class.sample.reads_before_processing == 0 else (reads_after_processing / run_class.sample.reads_before_processing) * 100

    runmain.parameter_set = parameter_set
    runmain.suprun = run_class.suprun
    runmain.project = project
    runmain.sample = sample
    runmain.name = run_class.prefix
    runmain.params_file_path = run_class.params_file_path
    runmain.processed_reads_r1 = run_class.sample.r1.current
    runmain.processed_reads_r2 = run_class.sample.r2.current
    runmain.assembly_performed = assembly_exists
    runmain.assembly_method = run_class.assembly_drone.assembly_method.name
    runmain.reads_after_processing = f"{reads_after_processing:,}"
    runmain.reads_proc_percent = round(reads_proc_percent, 2)
    runmain.host_depletion = host_depletion_method
    runmain.host_depletion_performed = host_depletion
    runmain.host_depletion_args = run_class.depletion_drone.classifier_method.args
    runmain.host_depletion_db = run_class.depletion_drone.classifier_method.db_name
    runmain.enrichment_performed = enrichment
    runmain.enrichment = enrichment_method
    runmain.enrichment_args = run_class.enrichment_drone.classifier_method.args
    runmain.enrichment_db = run_class.enrichment_drone.classifier_method.db_name
    runmain.assembly_max = (
        f"{run_class.assembly_drone.contig_summary['contig_length'].max():,}"
    )
    runmain.remap = run_class.remapping_method.name
    runmain.remap_args = run_class.remapping_method.args
    runmain.read_classification = (
        run_class.read_classification_drone.classifier_method.name
    )
    runmain.contig_classification = (
        run_class.contig_classification_drone.classifier_method.name
    )
    runmain.runtime = f"{run_class.exec_time / 60:.2f} m"
    runmain.report = tag
    runmain.last_modified = str(datetime.datetime.now())

    runmain.save()

    if run_read_register is not None:
        run_read_register.qc_reads_r1 = run_class.sample.r1.clean_filepath
        run_read_register.qc_reads_r2 = run_class.sample.r2.clean_filepath
        run_read_register.enriched_reads_r1 = run_class.sample.r1.enriched
        run_read_register.enriched_reads_r2 = run_class.sample.r2.enriched
        run_read_register.enriched_excluded_reads_r1 = run_class.sample.r1.enriched_excluded
        run_read_register.enriched_excluded_reads_r2 = run_class.sample.r2.enriched_excluded
        run_read_register.depleted_reads_r1 = run_class.sample.r1.depleted
        run_read_register.depleted_reads_r2 = run_class.sample.r2.depleted
        run_read_register.depleted_excluded_reads_r1 = run_class.sample.r1.depleted_excluded
        run_read_register.depleted_excluded_reads_r2 = run_class.sample.r2.depleted_excluded
        run_read_register.save()
    
    return runmain


def Update_Run_Detail(run_class: RunMainTree_class, parameter_set: ParameterSet):
    """
    Update ALL run TABLES for one run_class.:
    - RunMain,
    - RunDetail,
    - RunAssembly,
    - ReadClassification,
    - ContigClassification,
    - RunRemapMain,
    - ReferenceMap_Main
    - ReferenceContigs
    - FinalReport,

    :param run_class:
    :return: run_data
    """
    # Sample_update_combinations(run_class)

    sample, runmain, _ = get_run_parents(run_class, parameter_set)

    if sample is None or runmain is None:
        return

    try:
        run_detail = RunDetail.objects.get(run=runmain)
        run_detail.run = runmain
        run_detail.sample = sample
        run_detail.max_depth = run_class.run_detail_report.max_depth  #
        run_detail.max_depthR = run_class.run_detail_report.max_depthR  #
        run_detail.max_gaps = run_class.run_detail_report.max_gaps  #
        run_detail.max_prop = run_class.run_detail_report.max_prop  #
        run_detail.max_mapped = (run_class.run_detail_report.max_mapped,)  #
        run_detail.input = run_class.run_detail_report.input  #
        run_detail.enriched_reads = run_class.run_detail_report.enriched_reads  #
        run_detail.enriched_reads_percent = (
            run_class.run_detail_report.enriched_reads_percent
        )  #
        run_detail.depleted_reads = run_class.run_detail_report.depleted_reads  #
        run_detail.depleted_reads_percent = (
            run_class.run_detail_report.depleted_reads_percent
        )  #
        run_detail.processed = run_class.run_detail_report.processed  #
        run_detail.processed_percent = run_class.run_detail_report.processed_percent  #
        run_detail.sift_preproc = run_class.run_detail_report.sift_preproc  #
        run_detail.sift_remap = run_class.run_detail_report.sift_remap  #
        run_detail.sift_removed_pprc = run_class.run_detail_report.sift_removed_pprc
        run_detail.processing_final = run_class.run_detail_report.processing_final  #
        run_detail.processing_final_percent = (
            run_class.run_detail_report.processing_final_percent
        )  #
        run_detail.merged = run_class.run_detail_report.merged  #
        run_detail.merged_number = run_class.run_detail_report.merged_number  #
        run_detail.merged_files = run_class.run_detail_report.merged_files  #

        run_detail.save()

    except RunDetail.DoesNotExist:
        run_detail = RunDetail(
            run=runmain,
            sample=sample,
            max_depth=run_class.run_detail_report.max_depth,  #
            max_depthR=run_class.run_detail_report.max_depthR,  #
            max_gaps=run_class.run_detail_report.max_gaps,  #
            max_prop=run_class.run_detail_report.max_prop,  #
            max_mapped=run_class.run_detail_report.max_mapped,  #
            input=run_class.run_detail_report.input,  #
            enriched_reads=run_class.run_detail_report.enriched_reads,  #
            enriched_reads_percent=run_class.run_detail_report.enriched_reads_percent,  #
            depleted_reads=run_class.run_detail_report.depleted_reads,  #
            depleted_reads_percent=run_class.run_detail_report.depleted_reads_percent,  #
            processed=run_class.run_detail_report.processed,  #
            processed_percent=run_class.run_detail_report.processed_percent,  #
            sift_preproc=run_class.run_detail_report.sift_preproc,  #
            sift_remap=run_class.run_detail_report.sift_remap,  #
            sift_removed_pprc=run_class.run_detail_report.sift_removed_pprc,
            processing_final=run_class.run_detail_report.processing_final,  #
            processing_final_percent=run_class.run_detail_report.processing_final_percent,  #
            merged=run_class.run_detail_report.merged,  #
            merged_number=run_class.run_detail_report.merged_number,  #
            merged_files=run_class.run_detail_report.merged_files,  #
        )

        run_detail.save()


def Update_Run_Detail_noCheck(run_class: RunMainTree_class, parameter_set: ParameterSet):
    """
    Update ALL run TABLES for one run_class.:
    - RunMain,
    - RunDetail,
    - RunAssembly,
    - ReadClassification,
    - ContigClassification,
    - RunRemapMain,
    - ReferenceMap_Main
    - ReferenceContigs
    - FinalReport,

    :param run_class:
    :return: run_data
    """
    # Sample_update_combinations(run_class)

    sample, runmain, _ = get_run_parents(run_class, parameter_set)

    if sample is None or runmain is None:
        return

    run_detail_exists = RunDetail.objects.filter(run=runmain, sample=sample).exists()

    if run_detail_exists:
        run_detail = RunDetail.objects.get(run=runmain, sample=sample)

        run_detail.run = runmain
        run_detail.sample = sample
        run_detail.max_depth = run_class.run_detail_report.max_depth  #
        run_detail.max_depthR = run_class.run_detail_report.max_depthR  #
        run_detail.max_gaps = run_class.run_detail_report.max_gaps  #
        run_detail.max_prop = run_class.run_detail_report.max_prop  #
        run_detail.max_mapped = run_class.run_detail_report.max_mapped  #
        run_detail.input = run_class.run_detail_report.input  #
        run_detail.enriched_reads = run_class.run_detail_report.enriched_reads  #
        run_detail.enriched_reads_percent = (
            run_class.run_detail_report.enriched_reads_percent
        )  #
        run_detail.depleted_reads = run_class.run_detail_report.depleted_reads  #
        run_detail.depleted_reads_percent = (
            run_class.run_detail_report.depleted_reads_percent
        )  #
        run_detail.processed = run_class.run_detail_report.processed  #
        run_detail.processed_percent = run_class.run_detail_report.processed_percent  #
        run_detail.sift_preproc = run_class.run_detail_report.sift_preproc  #
        run_detail.sift_remap = run_class.run_detail_report.sift_remap  #
        run_detail.sift_removed_pprc = run_class.run_detail_report.sift_removed_pprc
        run_detail.processing_final = run_class.run_detail_report.processing_final  #
        run_detail.processing_final_percent = (
            run_class.run_detail_report.processing_final_percent
        )  #
        run_detail.merged = run_class.run_detail_report.merged  #
        run_detail.merged_number = run_class.run_detail_report.merged_number  #
        run_detail.merged_files = run_class.run_detail_report.merged_files  #

        run_detail.save()

    else:
        run_detail = RunDetail(
            run=runmain,
            sample=sample,
            max_depth=run_class.run_detail_report.max_depth,  #
            max_depthR=run_class.run_detail_report.max_depthR,  #
            max_gaps=run_class.run_detail_report.max_gaps,  #
            max_prop=run_class.run_detail_report.max_prop,  #
            max_mapped=run_class.run_detail_report.max_mapped,  #
            input=run_class.run_detail_report.input,  #
            enriched_reads=run_class.run_detail_report.enriched_reads,  #
            enriched_reads_percent=run_class.run_detail_report.enriched_reads_percent,  #
            depleted_reads=run_class.run_detail_report.depleted_reads,  #
            depleted_reads_percent=run_class.run_detail_report.depleted_reads_percent,  #
            processed=run_class.run_detail_report.processed,  #
            processed_percent=run_class.run_detail_report.processed_percent,  #
            sift_preproc=run_class.run_detail_report.sift_preproc,  #
            sift_remap=run_class.run_detail_report.sift_remap,  #
            sift_removed_pprc=run_class.run_detail_report.sift_removed_pprc,
            processing_final=run_class.run_detail_report.processing_final,  #
            processing_final_percent=run_class.run_detail_report.processing_final_percent,  #
            merged=run_class.run_detail_report.merged,  #
            merged_number=run_class.run_detail_report.merged_number,  #
            merged_files=run_class.run_detail_report.merged_files,  #
        )

        run_detail.save()


def Update_Run_Assembly(run_class: RunMainTree_class, parameter_set: ParameterSet):
    """
    Update ALL run TABLES for one run_class.:
    - RunMain,
    - RunDetail,
    - RunAssembly,
    - ReadClassification,
    - ContigClassification,
    - RunRemapMain,
    - ReferenceMap_Main
    - ReferenceContigs
    - FinalReport,

    :param run_class:
    :return: run_data
    """
    # Sample_update_combinations(run_class)

    sample, runmain, _ = get_run_parents(run_class, parameter_set)

    if sample is None or runmain is None:
        return

    try:
        run_assembly = RunAssembly.objects.get(run=runmain, sample=sample)
        run_assembly.performed = run_class.assembly_report.performed
        run_assembly.method = run_class.assembly_report.assembly_soft
        run_assembly.args = run_class.assembly_report.assembly_args
        run_assembly.contig_number = run_class.assembly_report.assembly_number
        run_assembly.contig_max = run_class.assembly_report.assembly_max
        run_assembly.contig_min = run_class.assembly_report.assembly_min
        run_assembly.contig_mean = run_class.assembly_report.assembly_mean
        run_assembly.contig_trim = run_class.assembly_report.assembly_trim
        run_assembly.assembly_contigs = run_class.assembly_drone.assembly_file_fasta_gz
        run_assembly.save()

    except RunAssembly.DoesNotExist:
        run_assembly = RunAssembly(
            run=runmain,
            sample=sample,
            performed=run_class.assembly_report.performed,
            method=run_class.assembly_report.assembly_soft,
            args=run_class.assembly_report.assembly_args,  #
            contig_number=run_class.assembly_report.assembly_number,
            contig_max=run_class.assembly_report.assembly_max,
            contig_min=run_class.assembly_report.assembly_min,
            contig_mean=run_class.assembly_report.assembly_mean,
            contig_trim=run_class.assembly_report.assembly_trim,
            assembly_contigs=run_class.assembly_drone.assembly_file_fasta_gz,
        )
        run_assembly.save()


def Update_Run_Classification(run_class: RunMainTree_class, parameter_set: ParameterSet):
    """
    Update ALL run TABLES for one run_class.:
    - RunMain,
    - RunDetail,
    - RunAssembly,
    - ReadClassification,
    - ContigClassification,
    - RunRemapMain,
    - ReferenceMap_Main
    - ReferenceContigs
    - FinalReport,

    :param run_class:
    :return: run_data
    """
    # Sample_update_combinations(run_class)

    sample, runmain, _ = get_run_parents(run_class, parameter_set)

    try:
        read_classification = ReadClassification.objects.get(run=runmain, sample=sample)

        read_classification.read_classification_report = (
            run_class.read_classification_summary
        )
        read_classification.performed = run_class.read_classification_results.performed
        read_classification.method = run_class.read_classification_results.method
        read_classification.args = run_class.read_classification_results.args
        read_classification.db = run_class.read_classification_results.db
        read_classification.classification_number = (
            run_class.read_classification_results.classification_number
        )
        read_classification.classification_minhit = (
            run_class.read_classification_results.classification_minhit
        )
        read_classification.success = run_class.read_classification_results.success
        read_classification.save()

    except ReadClassification.DoesNotExist:
        read_classification = ReadClassification(
            run=runmain,
            sample=sample,
            read_classification_report=run_class.read_classification_summary,
            performed=run_class.read_classification_results.performed,
            method=run_class.read_classification_results.method,
            args=run_class.read_classification_results.args,
            db=run_class.read_classification_results.db,
            classification_number=run_class.read_classification_results.classification_number,
            classification_minhit=run_class.read_classification_results.classification_minhit,
            success=run_class.read_classification_results.success,
        )
        read_classification.save()
    
    
    try:
        classifier_output = ClassifierOutput.objects.get(
            run=runmain,
            software_name = run_class.read_classification_results.method,
        )
    except ClassifierOutput.DoesNotExist:
        classifier_output = ClassifierOutput(
            run=runmain,
            software_name=run_class.read_classification_results.method,
        )
        classifier_output.save()
    
    if os.path.exists(run_class.read_classification_drone.classifier.report_path):
        ClassifierOutputFile.objects.update_or_create(
            classifier_output=classifier_output,
            file_path=run_class.read_classification_drone.classifier.report_path
        )

    try:
        contig_classification = ContigClassification.objects.get(
            run=runmain, sample=sample
        )

        contig_classification.contig_classification_report = (
            run_class.assembly_classification_summary
        )
        contig_classification.performed = (
            run_class.contig_classification_results.performed
        )
        contig_classification.method = run_class.contig_classification_results.method
        contig_classification.args = run_class.contig_classification_results.args
        contig_classification.db = run_class.contig_classification_results.db
        contig_classification.classification_number = (
            run_class.contig_classification_results.classification_number
        )
        contig_classification.classification_minhit = (
            run_class.contig_classification_results.classification_minhit
        )
        contig_classification.save()

    except ContigClassification.DoesNotExist:
        contig_classification = ContigClassification(
            run=runmain,
            sample=sample,
            contig_classification_report=run_class.assembly_classification_summary,
            performed=run_class.contig_classification_results.performed,
            method=run_class.contig_classification_results.method,
            args=run_class.contig_classification_results.args,
            db=run_class.contig_classification_results.db,
            classification_number=run_class.contig_classification_results.classification_number,
            classification_minhit=run_class.contig_classification_results.classification_minhit,
            # success=run_class.contig_classification_results.success,
        )
        contig_classification.save()

    try:
        classifier_output = ClassifierOutput.objects.get(
            run=runmain,
            software_name=contig_classification.method,
        )
    except ClassifierOutput.DoesNotExist:
        classifier_output = ClassifierOutput(
            run=runmain,
            software_name=contig_classification.method,
        )
        classifier_output.save()
    
    if os.path.exists(run_class.contig_classification_drone.classifier.report_path):
        ClassifierOutputFile.objects.update_or_create(
            classifier_output=classifier_output,
            file_path=run_class.contig_classification_drone.classifier.report_path
        )

    for _ref, row in run_class.raw_targets.iterrows():
        if row.status:
            status = RawReference.STATUS_MAPPED
        else:
            status = RawReference.STATUS_UNMAPPED

        try:
            remap_target = RawReference.objects.get(
                run=runmain,
                taxid=row.taxid,
                accid=row.accid,
            )
        except RawReference.DoesNotExist:
            remap_target = RawReference(
                run=runmain,
                taxid=row.taxid,
                accid=row.accid,
                status=status,
                description=summarize_description(row.description, max_length=200),
                counts=row.counts,
                classification_source=row.source,
            )

            remap_target.save()


def translate_classification_success(success):

    if success == "reads":
        return "1"
    if success == "contigs":
        return "2"
    if success == "reads and contigs":
        return "3"

    else:
        return "0"


def summarize_description(description, max_length=100):
    if description is None:
        return ""
    if len(description) > max_length:
        return description[:max_length]

    return description


def Update_Targets(run_class: RunMainTree_class, runmain):

    for target in run_class.metadata_tool.remap_targets:
        try:
            raw_reference = RawReference.objects.get(
                run=runmain,
                taxid=target.taxid,
                accid=target.accid,
            )
            raw_reference.status = RawReference.STATUS_MAPPED
            raw_reference.save()

        except RawReference.DoesNotExist:
            raw_reference = RawReference(
                run=runmain,
                taxid=target.taxid,
                accid=target.accid,
                status=RawReference.STATUS_MAPPED,
                description=summarize_description(target.description, 200),
            )

            raw_reference.save()


@transaction.atomic
def Update_RemapMain(
    run_class: RunMainTree_class,
    runmain: RunMain,
    sample: PIProject_Sample,
    parameter_set: ParameterSet,
):

    try:
        remap_main = RunRemapMain.objects.get(run=runmain, sample=sample)
        remap_main.merged_log = run_class.merged_classification_summary
        remap_main.missing_log = run_class.raw_classification_missing_accids
        remap_main.remap_plan = run_class.remap_plan_path
        remap_main.performed = run_class.remap_main.performed
        remap_main.method = run_class.remap_main.method
        remap_main.found_total = run_class.remap_main.found_total
        remap_main.coverage_maximum = run_class.remap_main.coverage_max
        remap_main.coverage_minimum = run_class.remap_main.coverage_min
        remap_main.success = run_class.remap_main.success
        remap_main.save()

    except RunRemapMain.DoesNotExist:
        remap_main = RunRemapMain(
            run=runmain,
            sample=sample,
            merged_log=run_class.merged_classification_summary,
            missing_log = run_class.raw_classification_missing_accids,
            remap_plan=run_class.remap_plan_path,
            performed=run_class.remap_main.performed,
            method=run_class.remap_main.method,
            found_total=run_class.remap_main.found_total,
            coverage_maximum=run_class.remap_main.coverage_max,
            coverage_minimum=run_class.remap_main.coverage_min,
            success=run_class.remap_main.success,
        )
        remap_main.save()


def Update_FinalReport(run_class: RunMainTree_class, runmain, sample):

    for i, row in run_class.report.iterrows():
        if row["ID"] == "None":
            continue

        remap_targets = RawReference.objects.filter(
            run=runmain,
            taxid=row["taxid"],
        )

        counts = row["mapped"]

        if remap_targets.exists():
            for target in remap_targets:
                if target.counts is not None:
                    counts = target.counts

        classification_success = translate_classification_success(
            row["classification_success"]
        )

        try:
            report_row = FinalReport.objects.get(
                run=runmain,
                sample=sample,
                unique_id=row["unique_id"],
            )

        except FinalReport.DoesNotExist:
            report_row = FinalReport(
                run=runmain,
                sample=sample,
                unique_id=row["unique_id"],
                reference_length=row["contig_length"],
                taxid=row["taxid"],
                accid=row["ID"],
                reference_contig_str=row["contig_string"],
                simple_id=row["simple_id"],
                description=row["description"],
                ref_db=row["refdb"],
                coverage=row["coverage"],
                windows_covered=row["windows_covered"],
                depth=row["Hdepth"],
                depthR=row["HdepthR"],
                ngaps=row["ngaps"],
                mapped_reads=row["mapped"],
                error_rate=row["error_rate"],
                quality_avg=row["quality_avg"],
                ref_proportion=row["ref_prop"],
                mapped_proportion=row["mapped_prop"],
                mapping_success=row["mapping_success"],
                classification_success=row["classification_success"],
                refa_dotplot_exists=row["refa_dotplot_exists"],
                covplot_exists=row["covplot_exists"],
                refa_dotplot=row["refa_dotplot_path"],
                covplot=row["covplot_path"],
                bam_path=row["bam_path"],
                bai_path=row["bam_index_path"],
                reference_path=row["reference_path"],
                reference_index_path=row["reference_index_path"],
                reference_assembly_paf=row["reference_assembly_paf"],
                mapped_scaffolds_path=row["mapped_scaffolds_path"],
                mapped_scaffolds_index_path=row["mapped_scaffolds_index_path"],
            )

            report_row.save()

        try:
            raw_reference = RawReference.objects.get(
                run=runmain,
                taxid=row["taxid"],
                accid=row["ID"],
            )
            raw_reference.status = RawReference.STATUS_MAPPED
            raw_reference.save()

        except RawReference.DoesNotExist:
            raw_reference = RawReference(
                run=runmain,
                taxid=row["taxid"],
                accid=row["ID"],
                status=RawReference.STATUS_MAPPED,
                description=summarize_description(row["description"], max_length=200),
                counts=counts,
                classification_source=classification_success,
            )

            raw_reference.save()


def Update_RefMap_DB(run_class: RunMainTree_class, parameter_set: ParameterSet):
    """
    Update Remap TABLES with info on this run.

    :param run_class:
    :return: run_data
    """
    sample, run, _ = get_run_parents(run_class, parameter_set)

    for ref_map in run_class.remap_manager.mapped_instances:
        Update_ReferenceMap(ref_map, run, sample)


def Update_ReferenceMap(
    ref_map: Mapping_Instance,
    run: RunMain,
    sample: PIProject_Sample,
):
    """
    Updates the reference map data to TABLES.
    - ReferenceMap_Main,
    - ReferenceContigs
    """

    remap_targets = RawReference.objects.filter(
        run=run,
        taxid=ref_map.reference.target.taxid,
    )

    if remap_targets.exists():
        for target in remap_targets:
            target.status = RawReference.STATUS_MAPPED
            target.save()

    try:
        map_db = ReferenceMap_Main.objects.get(
            reference=ref_map.reference.target.acc_simple,
            taxid=ref_map.reference.target.taxid,
            sample=sample,
            run=run,
        )
        
    except ReferenceMap_Main.DoesNotExist:
        map_db = ReferenceMap_Main(
            reference=ref_map.reference.target.acc_simple,
            sample=sample,
            run=run,
            taxid=ref_map.reference.target.taxid,
            bam_file_path=ref_map.reference.read_map_sorted_bam,
            bai_file_path=ref_map.reference.read_map_sorted_bam_index,
            fasta_file_path=ref_map.reference.reference_file,
            fai_file_path=ref_map.reference.reference_fasta_index,
            mapped_subset_r1=ref_map.reference.mapped_subset_r1,
            mapped_subset_r2=ref_map.reference.mapped_subset_r2,
            mapped_subset_r1_fasta=ref_map.reference.mapped_subset_r1_fasta,
            mapped_subset_r2_fasta=ref_map.reference.mapped_subset_r2_fasta,
            vcf=ref_map.reference.vcf,
        )
        map_db.save()

    if ref_map.assembly is not None:
        remap_stats = ref_map.assembly.report.set_index("ID")

        for seqid, row in remap_stats.iterrows():
            try:
                map_db_seq = ReferenceContigs.objects.get(
                    reference=map_db, run=run, contig=seqid
                )
            except ReferenceContigs.DoesNotExist:
                map_db_seq = ReferenceContigs(
                    contig=seqid,
                    reference=map_db,
                    run=run,
                    depth=row["Hdepth"],
                    depthr=row["HdepthR"],
                    coverage=row["coverage"],
                )
                map_db_seq.save()

            # map_db_seq.report = run_class.report
            # map_db_seq.save()
