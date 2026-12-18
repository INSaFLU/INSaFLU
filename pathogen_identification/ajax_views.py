import os
from datetime import datetime
from typing import Dict, List, Optional

import pandas as pd
from Bio import SeqIO
from django.contrib.auth.decorators import login_required
from django.contrib.auth.models import User
from django.core.files.temp import NamedTemporaryFile
from django.db import IntegrityError, transaction
from django.db.models import Q
from django.db.models.query import QuerySet
from django.http import JsonResponse
from django.template.loader import render_to_string
from django.utils.safestring import mark_safe
from django.utils.translation import gettext_lazy as _
from django.views.decorators.csrf import csrf_protect
from django.views.decorators.http import require_POST

from constants.constants import Constants, FileType, TypePath
from fluwebvirus.settings import BASE_DIR, STATIC_ROOT, STATIC_URL
from managing_files.models import ProcessControler
from managing_files.models import ProjectSample as InsafluProjectSample
from pathogen_identification.constants_settings import \
    ConstantsSettings as PICS
from pathogen_identification.models import (FinalReport, ParameterSet,
                                            PIProject_Sample, Projects,
                                            RawReference, ReferenceMap_Main,
                                            ReferencePanel,
                                            ReferenceSourceFileMap, RunMain,
                                            SoftwareTreeNode, TelefluMapping,
                                            TeleFluProject, TeleFluSample)
from pathogen_identification.tables import (
    ReferenceSourceTable, TeleFluReferenceMapTable)
from pathogen_identification.utilities.reference_utils import (
    check_file_reference_submitted, check_user_reference_exists,
    create_combined_reference_from_maps)
from pathogen_identification.utilities.televir_bioinf import TelevirBioinf
from pathogen_identification.utilities.televir_parameters import \
    TelevirParameters
from pathogen_identification.utilities.utilities_general import \
    get_services_dir
from pathogen_identification.utilities.utilities_pipeline import (
    SoftwareTreeUtils, Utils_Manager)
from pathogen_identification.utilities.taxon_dashboard import (
    build_taxon_dashboard, resolve_project_tag_id,
    search_taxa_by_description, search_taxa_by_taxon_name)
from pathogen_identification.utilities.utilities_views import (
    RawReferenceUtils, ReportSorter, SampleReferenceManager,
    set_control_reports)
from pathogen_identification.views import (
    inject__added_references,
    inject_references as inject_references_views,
)
from settings.constants_settings import ConstantsSettings as CS
from settings.default_software_project_sample import DefaultProjectSoftware
from utils.process_SGE import ProcessSched
from utils.software import Software
from utils.utils import Utils


def simplify_name(name: str):
    return (
        name.replace("_", "_")
        .replace("-", "_")
        .replace(" ", "_")
        .replace(".", "_")
        .lower()
    )


def get_project_checked_boxes(request, project_pk):
        
    try:

        check_box_all_checked = request.POST.get("check_box_all", False)
        check_boxes = {
            key: value
            for key, value in request.session.items()
            if key.startswith(Constants.CHECK_BOX)
            and key != Constants.CHECK_BOX_ALL
            and value is True
            }

        if check_box_all_checked is True:
            sample_ids = PIProject_Sample.objects.filter(
                project__pk = project_pk
            ).values_list("pk", flat=True)
        else:
            sample_ids = []
            for key, value in check_boxes.items():
                if value:
                    sample_id = key.split("_")[-1]
                    if sample_id.isdigit():
                        sample_ids.append(int(sample_id))
    except Exception as e:
        print("Error in get_project_checked_boxes:", e)
        sample_ids = []

    return sample_ids

@login_required
@require_POST
def submit_sample_televir_combined_mapping(request):
    data = {"is_ok": False, "is_deployed": False, "no_references": False}

    if request.headers.get("x-requested-with") == "XMLHttpRequest":

        process_SGE = ProcessSched()

        sample_id = int(request.POST["sample_id"])
        sample = PIProject_Sample.objects.get(id=int(sample_id))

        user = sample.project.owner
        project = sample.project

        software_utils = SoftwareTreeUtils(user, project, sample=sample)
        runs_to_deploy = software_utils.check_runs_to_submit_metagenomics_sample(sample)
        reference_manager = SampleReferenceManager(sample)
        reference_utils = RawReferenceUtils(sample)

        count_references = reference_utils.query_sample_compound_references_regressive()

        if count_references.exists() is False:
            data["no_references"] = True
            return JsonResponse(data)

        try:
            if len(runs_to_deploy) > 0:
                for sample, leaves_to_deploy in runs_to_deploy.items():
                    for leaf in leaves_to_deploy:
                        metagenomics_run = reference_manager.mapping_run_from_leaf(leaf)
                        _ = process_SGE.set_submit_televir_sample_metagenomics(
                            user=request.user,
                            sample_pk=sample.pk,
                            leaf_pk=leaf.pk,
                            combined_analysis=True,
                            map_run_pk=metagenomics_run.pk,
                        )

                data["is_deployed"] = True

        except Exception as e:
            print(e)
            data["is_deployed"] = False

    data["is_ok"] = True
    return JsonResponse(data)


@login_required
@require_POST
def submit_sample_screening_televir(request):
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False}

        process_SGE = ProcessSched()

        sample_id = int(request.POST["sample_id"])
        sample = PIProject_Sample.objects.get(id=int(sample_id))

        user = sample.project.owner
        project = sample.project
        reference_manager = SampleReferenceManager(sample)

        software_utils = SoftwareTreeUtils(user, project, sample=sample)
        runs_to_deploy = software_utils.check_runs_to_submit_screening_sample(sample)

        reference_utils = RawReferenceUtils(sample)

        count_references = reference_utils.query_sample_compound_references_regressive()

        if count_references.exists() is False:
            data["no_references"] = True
            return JsonResponse(data)

        try:
            if len(runs_to_deploy) > 0:
                for sample, leaves_to_deploy in runs_to_deploy.items():
                    for leaf in leaves_to_deploy:
                        screening_run = reference_manager.screening_run_from_leaf(leaf)
                        _ = process_SGE.set_submit_televir_sample_metagenomics(
                            user=request.user,
                            sample_pk=sample.pk,
                            leaf_pk=leaf.pk,
                            map_run_pk=screening_run.pk,
                        )

                data["is_deployed"] = True

        except Exception as e:
            print(e)
            data["is_deployed"] = False

        data["is_ok"] = True
        return JsonResponse(data)


def check_reference_mapped(sample_id, reference: RawReference):
    return RawReference.objects.filter(
        accid=reference.accid,
        run__status__in=[
            RunMain.STATUS_PREP,
            RunMain.STATUS_RUNNING,
            RunMain.STATUS_FINISHED,
        ],
        run__run_type__in=[RunMain.RUN_TYPE_MAP_REQUEST],
        run__sample__pk=sample_id,
        run__parameter_set__status__in=[
            ParameterSet.STATUS_QUEUED,
            ParameterSet.STATUS_RUNNING,
            ParameterSet.STATUS_FINISHED,
        ],
    ).exists()


def deploy_remap(
    sample: PIProject_Sample, project: Projects, reference_id_list: list = []
):
    process_SGE = ProcessSched()

    data = {"is_ok": True, "is_deployed": False, "is_empty": False, "message": ""}
    user = sample.project.owner
    sample_id = sample.pk
    reference_manager = SampleReferenceManager(sample)

    ### check if all references are already mapped
    # reference_id_list = request.POST.getlist("reference_ids[]")
    added_references = RawReference.objects.filter(
        run__sample__pk=sample_id, run__run_type=RunMain.RUN_TYPE_STORAGE
    )

    if len(reference_id_list) == 0 and len(added_references) == 0:
        data["is_empty"] = True
        data["message"] = "No references to deploy"
        return data

    #### check among reference id list

    references_mapped_dict: Dict[str, list] = {}

    for reference_id in reference_id_list:
        reference = RawReference.objects.get(pk=int(reference_id))
        if check_reference_mapped(sample_id, reference):

            if reference.accid is None:
                continue
            indices = (
                RawReference.objects.filter(
                    accid=reference.accid,
                    run__status__in=[
                        RunMain.STATUS_RUNNING,
                        RunMain.STATUS_FINISHED,
                    ],
                    run__run_type__in=[RunMain.RUN_TYPE_MAP_REQUEST],
                    run__sample__pk=sample_id,
                )
                .values_list("run__parameter_set__leaf__tree_index", flat=True)
                .distinct()
            )

            references_mapped_dict[reference.accid] = list(indices)

    ##### check among added references

    for added_reference in added_references:
        if check_reference_mapped(sample_id, added_reference):

            ref_workflows = (
                RawReference.objects.filter(
                    accid=added_reference.accid,
                    run__status__in=[
                        RunMain.STATUS_RUNNING,
                        RunMain.STATUS_FINISHED,
                    ],
                    run__run_type__in=[RunMain.RUN_TYPE_MAP_REQUEST],
                    run__sample__pk=sample_id,
                )
                .values_list("run__parameter_set__leaf__tree_index", flat=True)
                .distinct()
            )

            if added_reference.accid in references_mapped_dict:
                references_mapped_dict[added_reference.accid].extend(
                    list(ref_workflows)
                )
            elif added_reference.accid is not None:
                references_mapped_dict[added_reference.accid] = list(ref_workflows)

    software_utils = SoftwareTreeUtils(user, sample.project, sample=sample)
    runs_to_deploy, _workflow_deployed_dict = (
        software_utils.check_runs_to_submit_mapping_only(sample)
    )

    if len(runs_to_deploy) == 0:
        return data

    try:

        deployed = 0
        deployed_refs = {
            leaf: {"deployed": [], "not_deployed": []}
                for leaf in runs_to_deploy[sample]
        }
        leaves_to_deploy = runs_to_deploy.get(sample, [])

        reference_utils = RawReferenceUtils(sample)

        count_references = (
            reference_utils.query_sample_compound_references_regressive()
        )

        if count_references.exists() is False:
            return data

        for leaf in leaves_to_deploy:

            references_added = []
            references_to_add: List[RawReference] = []

            for reference_id in reference_id_list:
                reference = RawReference.objects.get(pk=int(reference_id))
                if reference.accid in references_mapped_dict:
                    if leaf.pk in references_mapped_dict[reference.accid]:
                        deployed_refs[leaf]["not_deployed"].append(
                            reference.accid
                        )
                        continue

                references_to_add.append(reference)
                reference.save()

                references_added.append(reference.accid)

            for added_reference in added_references:
                if added_reference.accid in references_mapped_dict:
                    if (
                        leaf.index
                        in references_mapped_dict[added_reference.accid]
                    ):
                        deployed_refs[leaf]["not_deployed"].append(
                            added_reference.accid
                        )
                        continue
                added_reference.pk = None

                references_to_add.append(added_reference)
                references_added.append(added_reference.accid)

            if len(references_added) == 0:
                continue

            mapping_run = reference_manager.mapping_request_run_from_leaf(leaf)
            for reference in references_to_add:
                reference.pk = None
                reference.run = mapping_run
                reference.save()

            _taskID = process_SGE.set_submit_televir_sample_metagenomics(
                user=user,
                sample_pk=sample.pk,
                leaf_pk=leaf.pk,
                mapping_request=True,
                map_run_pk=mapping_run.pk,
            )
            deployed += 1
            deployed_refs[leaf]["deployed"] = references_added

        data["is_deployed"] = True
        message = f"Sample {sample.name}, deployed {deployed} run{['', 's'][int(deployed != 1)]}. "
        total_runs_deployed = 0

        for leaf in leaves_to_deploy:
            if len(deployed_refs[leaf]["deployed"]) > 0:
                message += f"Leaf {leaf.tree_index}, deployed references: {', '.join(deployed_refs[leaf]['deployed'])}. "
                total_runs_deployed += 1

            if len(deployed_refs[leaf]["not_deployed"]) > 0:
                message += f"References: {', '.join(deployed_refs[leaf]['not_deployed'])} already mapped for Leaf {leaf.tree_index}. "

        if total_runs_deployed == 0:
            data["is_deployed"] = False

        data["message"] = message
        data["is_ok"] = True

    except Exception as e:
        print(e)
        data["is_ok"] = False

    return data


@login_required
@require_POST
def submit_sample_mapping_televir(request):
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": True, "is_deployed": False, "is_empty": False, "message": ""}

        sample_id = int(request.POST["sample_id"])
        sample = PIProject_Sample.objects.get(id=int(sample_id))
        project = sample.project
        reference_id_list = request.POST.getlist("reference_ids[]")

        data = deploy_remap(sample, project, reference_id_list)

        return JsonResponse(data)

    return JsonResponse({"is_ok": False})

def control_references_to_map(project, controls) -> QuerySet[RawReference]:
    """
    get references to map
    """
    ### References in this project in general
    references = RawReference.objects.filter(
        run__project = project,
    )

    ### already mapped in control (to exclude)
    references_control_mapped = references.filter(
        run__sample__in = controls,
        status__in = [RawReference.STATUS_MAPPED, RawReference.STATUS_MAPPING],
    ).distinct("accid", "taxid").values_list("taxid", flat=True)

    ### Mapped only in samples
    references_control_unmapped= references.exclude(
        run__sample__in = controls,
    )
    ### Filter for mapped or mapping and filter out those already mapped in control
    references_control_unmapped = references_control_unmapped.filter(
        status__in = [RawReference.STATUS_MAPPED, RawReference.STATUS_MAPPING],
    ).distinct("accid", "taxid")

    references_control_unmapped = references_control_unmapped.exclude(
        taxid__in = references_control_mapped,
    ).distinct("accid", "taxid")

    return references_control_unmapped

@login_required
@require_POST
def submit_control_mapping(request):
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": True, "is_deployed": False, "is_empty": False, "message": ""}
        references = []
        errors = ""

        try:
            project_id = int(request.POST["project_id"])
            project = Projects.objects.get(id=int(project_id))
            user = request.user
            process_SGE = ProcessSched()

            if request.user != project.owner:
                data["is_ok"] = False
                data["message"] = "User is not the owner of the project"
                return JsonResponse(data)
            
            samples = PIProject_Sample.objects.filter(project__pk=project_id, is_control=True)
            software_utils = SoftwareTreeUtils(user, project)
            samples_submitted = 0
            references = control_references_to_map(project, samples)

            for sample in samples:

                runs_to_deploy, _ = software_utils.check_runs_to_submit_mapping_only(sample)

                if len(runs_to_deploy) == 0:
                    continue
                runs_to_deploy = runs_to_deploy.get(sample, [])
                for leaf in runs_to_deploy:
                    reference_manager = SampleReferenceManager(sample)
                    mapping_run = reference_manager.control_mapping_run_from_leaf(
                        leaf
                    )
                    ###############################

                    for reference in references:
                        reference.pk = None
                        reference.run = mapping_run
                        reference.save()

                    taskID = (
                        process_SGE.set_submit_televir_sample_metagenomics(
                            user=request.user,
                            sample_pk=sample.pk,
                            leaf_pk=leaf.pk,
                            mapping_request=True,
                            map_run_pk=mapping_run.pk,
                        )
                    )
                    samples_submitted += 1

        except Exception as e:
            print(e)
            import traceback
            traceback.print_exc()
            print("error")
            errors = f" Error deploying control mapping for project {project.name}"

            data["is_ok"] = False

        data["is_deployed"] = samples_submitted > 0
        data["samples_deployed"] = samples_submitted
        data["message"] = f"Deployed {samples_submitted} samples -- against {len(references)}. {errors}"

        return JsonResponse(data)


@login_required
@require_POST
def available_televir_files(request):

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False, "files": []}

        user_id = int(request.POST["user_id"])
        user = User.objects.get(id=user_id)
        files = ReferenceSourceFile.objects.filter(
            owner=user, is_deleted=False
        ).distinct("file")

        data["is_ok"] = True
        data["files"] = {file.pk: file.file for file in files}

        return JsonResponse(data)


@login_required
@require_POST
def submit_sample_mapping_panels(request):
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        process_SGE = ProcessSched()
        user = request.user
        data = {
            "is_ok": True,
            "is_deployed": False,
            "is_empty": False,
            "params_empty": False,
            "message": "",
        }

        sample_id = int(request.POST["sample_id"])
        sample = PIProject_Sample.objects.get(id=int(sample_id))

        project = sample.project
        software_utils = SoftwareTreeUtils(user, project)
        runs_to_deploy, _ = software_utils.check_runs_to_submit_mapping_only(sample)

        if len(runs_to_deploy) == 0:
            data["params_empty"] = True
            return JsonResponse(data)

        sample_panels = sample.panels_added

        if len(sample_panels) == 0:
            data["is_empty"] = True
            return JsonResponse(data)

        try:
            for sample, leaves_to_deploy in runs_to_deploy.items():
                for leaf in leaves_to_deploy:
                    for panel in sample_panels:
                        if panel.is_deleted:
                            continue

                        taskID = process_SGE.set_submit_televir_sample_panel_map(
                            user=request.user,
                            sample_pk=sample.pk,
                            leaf_pk=leaf.pk,
                            mapping_request=True,
                            panel_pk=panel.pk,
                        )
                        data["is_deployed"] = True

        except Exception as e:
            print(e)
            print("error")

            data["is_ok"] = False
        return JsonResponse(data)


@login_required
@require_POST
def submit_samples_mapping_panels(request):
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {
            "is_ok": True,
            "is_deployed": False,
            "is_empty": False,
            "samples_deployed": 0,
            "message": "",
        }

        process_SGE = ProcessSched()

        project_id = int(request.POST["project_id"])
        project = Projects.objects.get(id=int(project_id))
        user = request.user

        project_samples = PIProject_Sample.objects.filter(project=project)

        sample_ids = get_project_checked_boxes(request, project_id)
        if len(sample_ids) > 0:
            project_samples = project_samples.filter(pk__in=sample_ids)

        try:
            samples_submitted = 0
            errors = ""

            for sample in project_samples:
                reference_manager = SampleReferenceManager(sample)

                software_utils = SoftwareTreeUtils(user, project, sample=sample)
                
                runs_to_deploy, _ = (
                    software_utils.check_runs_to_submit_mapping_only(sample)
                )

                if len(runs_to_deploy) == 0:
                    continue

                sample_panels = sample.panels_added

                if len(sample_panels) == 0:
                    data["is_empty"] = True
                    continue

                try:
                    for sample, leaves_to_deploy in runs_to_deploy.items():
                        for leaf in leaves_to_deploy:
                            for panel in sample_panels:
                                if panel.is_deleted:
                                    continue

                                references = RawReference.objects.filter(panel=panel)
                                run_panel_copy = reference_manager.copy_panel(panel)

                                panel_mapping_run = reference_manager.mapping_request_panel_run_from_leaf(
                                    leaf, panel_pk=run_panel_copy.pk
                                )
                                for reference in references:
                                    reference.pk = None
                                    reference.run = panel_mapping_run
                                    reference.panel = run_panel_copy
                                    reference.save()

                                taskID = (
                                    process_SGE.set_submit_televir_sample_metagenomics(
                                        user=request.user,
                                        sample_pk=sample.pk,
                                        leaf_pk=leaf.pk,
                                        mapping_request=True,
                                        map_run_pk=panel_mapping_run.pk,
                                    )
                                )
                                data["is_deployed"] = True
                                samples_submitted += 1

                except Exception as e:
                    print(e)
                    print("error")

                    data["is_ok"] = False
                    errors += f" Error deploying sample {sample.name}"

        except Exception as e:
            print(e)
            print("error")

            data["is_ok"] = False
            data["message"] = errors

        data["message"] = f"Deployed {samples_submitted} samples. {errors}"

        return JsonResponse(data)


@login_required
@require_POST
def submit_project_samples_mapping_televir(request):
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {
            "is_ok": True,
            "is_deployed": False,
            "is_empty": False,
            "samples_deployed": 0,
            "message": "",
        }

        project_id = int(request.POST["project_id"])
        project = Projects.objects.get(id=int(project_id))

        project_samples = PIProject_Sample.objects.filter(project=project)

        sample_ids = get_project_checked_boxes(
            request, project_id
        )

        if len(sample_ids) > 0:
            project_samples = project_samples.filter(pk__in=sample_ids)

        try:
            data_dump = []
            for sample in project_samples:
                data = deploy_remap(sample, project, [])
                data_dump.append(data)

            data["is_deployed"] = any([d["is_deployed"] for d in data_dump])
            data["is_ok"] = True
            data["samples_deployed"] = sum([d["is_deployed"] for d in data_dump])

            data["message"] = "\n".join(
                [d["message"] for d in data_dump if d["message"]]
            )

        except Exception as e:
            print(e)
            data["is_ok"] = False

        return JsonResponse(data)


@login_required
@require_POST
def get_all_samples_selected(request):
    """
    get all sample ids for selected samples
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "sample_ids": []}

        project_id = int(request.POST["project_id"])
        project = Projects.objects.get(id=int(project_id))

        sample_ids = PIProject_Sample.objects.filter(
            project=project, is_deleted_in_file_system=False
        ).values_list("pk", flat=True)
        sample_ids = [str(sample_id) for sample_id in sample_ids]

        if len(sample_ids) > 0:
            data["sample_ids"] = sample_ids

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def deploy_ProjectPI(request):
    """
    prepare data for deployment of pathogen identification.
    """

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False}

        process_SGE = ProcessSched()

        project_id = int(request.POST["project_id"])
        project = Projects.objects.get(id=int(project_id))

        user_id = int(request.POST["user_id"])
        user = User.objects.get(id=int(user_id))
        sample_ids = get_project_checked_boxes(
            request, project_id
        )
        if len(sample_ids) == 0:
            samples = PIProject_Sample.objects.filter(
                project=project, is_deleted_in_file_system=False
            )
        else:
            samples = PIProject_Sample.objects.filter(
                project=project, is_deleted_in_file_system=False, pk__in=sample_ids
            )

        software_utils = SoftwareTreeUtils(user, project)

        try:
            for sample in samples:

                runs_to_deploy = software_utils.check_and_set_runs_to_deploy_sample(sample)

                if len(runs_to_deploy) > 0:
                    (job_name_wait, job_name) = user.profile.get_name_slurm_seq(
                        PICS.PROCESS_TYPE_DEPLOYMENT, Constants.PROCESS_REGULAR
                    )

                    from pathogen_identification.models import RunBatch
                    run_batch = RunBatch.objects.create(project=project)
                    run_batch.nodes.set([leaf for _, leaves in runs_to_deploy.items() for leaf in leaves])
                    run_batch.save()

                    for sample, _ in runs_to_deploy.items():

                        taskID = process_SGE.set_submit_televir_sample(
                            user=user,
                            batch_pk=run_batch.pk,
                            sample_pk=sample.pk,
                            job_name=job_name,
                            vect_job_name_wait=[job_name_wait]
                        )

                    data["is_deployed"] = True

        except Exception as e:
            print(e)
            data["is_deployed"] = False

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def deploy_ProjectPI_combined_runs(request):
    """
    prepare data for deployment of pathogen identification.
    """

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False}

        process_SGE = ProcessSched()

        project_id = int(request.POST["project_id"])
        project = Projects.objects.get(id=int(project_id))

        user_id = int(request.POST["user_id"])
        user = User.objects.get(id=int(user_id))

        samples = PIProject_Sample.objects.filter(
            project=project, is_deleted_in_file_system=False
        )

        sample_ids = get_project_checked_boxes(
            request, project_id)
        
        if len(sample_ids) > 0:
            samples = samples.filter(pk__in=sample_ids)
        else:
            samples = PIProject_Sample.objects.filter(
                project=project, is_deleted_in_file_system=False
            )

        try:

            samples_deployed = 0

            for sample in samples:

                reference_utils = RawReferenceUtils(sample)

                count_references = (
                    reference_utils.query_sample_compound_references_regressive()
                )

                if count_references.exists() is False:
                    continue

                ####
                ####

                software_utils = SoftwareTreeUtils(user, project, sample=sample)
                runs_to_deploy = (
                    software_utils.check_runs_to_submit_metagenomics_sample(sample)
                )
                for sample, leaves_to_deploy in runs_to_deploy.items():

                    reference_manager = SampleReferenceManager(sample)
                    for leaf in leaves_to_deploy:
                        metagenomics_run = reference_manager.mapping_run_from_leaf(leaf)

                        taskID = process_SGE.set_submit_televir_sample_metagenomics(
                            user=request.user,
                            sample_pk=sample.pk,
                            leaf_pk=leaf.pk,
                            combined_analysis=True,
                            map_run_pk=metagenomics_run.pk,
                        )

                samples_deployed += 1

            if samples_deployed > 0:
                data["is_deployed"] = True

        except Exception as e:
            print(e)
            data["is_deployed"] = False

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def submit_televir_project_sample(request):
    """
    submit a new sample to televir project
    """
    data = {"is_ok": False, "is_deployed": False}
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        try:
            
            process_SGE = ProcessSched()
            user = request.user

            sample_id = int(request.POST["sample_id"])
            sample = PIProject_Sample.objects.get(id=int(sample_id))
            project = Projects.objects.get(id=int(sample.project.pk))

            software_utils = SoftwareTreeUtils(user, project=project)
            runs_to_deploy = software_utils.check_and_set_runs_to_deploy_sample(sample)
        except:
            import traceback
            traceback.print_exc()
            print("Error occurred while checking runs to deploy")

        try:
            if len(runs_to_deploy) > 0:

                (job_name_wait, job_name) = user.profile.get_name_slurm_seq(
                    PICS.PROCESS_TYPE_DEPLOYMENT, Constants.PROCESS_REGULAR
                )

                from pathogen_identification.models import RunBatch
                run_batch = RunBatch.objects.create(project=project)
                run_batch.nodes.set([leaf for _, leaves in runs_to_deploy.items() for leaf in leaves])
                run_batch.save()
            
                for sample, _ in runs_to_deploy.items():
                    _ = process_SGE.set_submit_televir_sample(
                        user=request.user,
                        batch_pk=run_batch.pk,
                        sample_pk=sample.pk,
                        job_name = job_name,
                        vect_job_name_wait=[job_name_wait]
                    )

                data["is_deployed"] = True

        except Exception as e:
            print(e)
            data["is_deployed"] = False
        print(data)
        data["is_ok"] = True

    return JsonResponse(data)


@login_required
@require_POST
def Project_explify_merge(request):
    """
    submit a new sample to televir project
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False}

        process_SGE = ProcessSched()
        user = request.user
        utils: Utils = Utils()
        try:
            temp_directory = utils.get_temp_dir()

            project_id = int(request.POST["project_id"])
            project = Projects.objects.get(id=int(project_id))

            rpip_file = request.FILES["rpip_file"]
            upip_file = request.FILES["upip_file"]

            rpip_report_path = os.path.join(
                temp_directory,
                rpip_file.name.replace(" ", "_").replace("(", "_").replace(")", "_"),
            )
            upip_report_path = os.path.join(
                temp_directory,
                upip_file.name.replace(" ", "_").replace("(", "_").replace(")", "_"),
            )

            with open(rpip_report_path, "wb") as f:
                f.write(rpip_file.file.read())
            with open(upip_report_path, "wb") as f:
                f.write(upip_file.file.read())

        except Exception as e:
            print(e)
            return JsonResponse(data)

        ### check process not running for this project
        process_controler = ProcessControler()
        try:
            ProcessControler.objects.get(
                owner__id=user.pk,
                name=process_controler.get_name_televir_project_merge_explify(
                    project_pk=project.pk,
                ),
                is_running=True,
            )

        except ProcessControler.DoesNotExist:
            all_reports = FinalReport.objects.filter(
                run__project__pk=int(project.pk)
            ).order_by("-coverage")

            televir_reports = pd.DataFrame.from_records(all_reports.values())

            report_path = os.path.join(
                temp_directory, f"televir_project.{project.pk}.tsv"
            )
            televir_reports.to_csv(report_path, sep="\t", index=False)

            _ = process_SGE.set_submit_televir_explify_merge(
                user=request.user,
                project_pk=project.pk,
                rpip_filepath=rpip_report_path,
                upip_filepath=upip_report_path,
                televir_report_filepath=report_path,
                out_dir=temp_directory,
            )

            data["is_deployed"] = True

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def Project_explify_merge_external(request):
    """
    merge explify rpip and upip reports to televir report, all provided by user.
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False}

        process_SGE = ProcessSched()
        user = request.user
        utils: Utils = Utils()
        try:
            temp_directory = utils.get_temp_dir()

            rpip_file = request.FILES["rpip_file"]
            upip_file = request.FILES["upip_file"]
            project_file = request.FILES["project_file"]

            rpip_report_path = os.path.join(
                temp_directory,
                rpip_file.name.replace(" ", "_").replace("(", "_").replace(")", "_"),
            )
            upip_report_path = os.path.join(
                temp_directory,
                upip_file.name.replace(" ", "_").replace("(", "_").replace(")", "_"),
            )

            report_path = os.path.join(
                temp_directory,
                project_file.name.replace(" ", "_").replace("(", "_").replace(")", "_"),
            )

            with open(rpip_report_path, "wb") as f:
                f.write(rpip_file.file.read())
            with open(upip_report_path, "wb") as f:
                f.write(upip_file.file.read())
            with open(report_path, "wb") as f:
                f.write(project_file.file.read())

        except Exception as e:
            print(e)
            return JsonResponse(data)

        ### check process not running for this project
        process_controler = ProcessControler()
        try:
            ProcessControler.objects.get(
                owner__id=user.pk,
                name=process_controler.get_name_televir_project_merge_explify_external(
                    user_pk=user.pk,
                ),
                is_running=True,
            )

        except ProcessControler.DoesNotExist:
            taskID = process_SGE.set_submit_televir_explify_merge_external(
                user=request.user,
                rpip_filepath=rpip_report_path,
                upip_filepath=upip_report_path,
                televir_report_filepath=report_path,
                out_dir=temp_directory,
            )

            data["is_deployed"] = True

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def Update_televir_project(request):
    """
    update televir project
    """

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False}

        process_SGE = ProcessSched()
        user = request.user

        project_id = int(request.POST["project_id"])
        project = Projects.objects.get(id=int(project_id))

        try:
            _ = process_SGE.set_submit_update_televir_project(
                user=request.user,
                project_id=project.pk,
            )

            data["is_deployed"] = True

        except Exception as e:
            print(e)
            data["is_deployed"] = False

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def Project_explify_delete_external(request):
    """
    delete external televir report
    """

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False}

        process_SGE = ProcessSched()
        user = request.user
        utils: Utils = Utils()
        try:
            output_file_merged = os.path.join(
                get_services_dir(user), "merged_televir_explify.tsv"
            )
            os.remove(output_file_merged)
        except Exception as e:
            print(e)
            return JsonResponse(data)

        data["is_ok"] = True
        return JsonResponse(data)


@require_POST
def kill_televir_project_sample(request):
    """
    kill all processes a sample, set queued to false
    """
    print("kill_televir_project_sample")
    
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False}

        process_SGE = ProcessSched()
        user = request.user

        sample_id = int(request.POST["sample_id"])
        sample = PIProject_Sample.objects.get(id=int(sample_id))
        project = Projects.objects.get(id=int(sample.project.pk))

        runs_params = ParameterSet.objects.filter(
            sample=sample,
            status__in=[
                ParameterSet.STATUS_RUNNING,
                ParameterSet.STATUS_QUEUED,
            ],
        )

        for single_run_param in runs_params:
            try:  # kill process

                if single_run_param.status == ParameterSet.STATUS_RUNNING:
                    single_run_param.delete_run_data()
                
                process_SGE.kill_televir_process_controler_runs(
                    user.pk, project.pk, sample.pk, single_run_param.leaf.pk
                )

                single_run_param.status = ParameterSet.STATUS_KILLED
                single_run_param.save()

            except ProcessControler.DoesNotExist as e:
                print(e)
                print("ProcessControler.DoesNotExist")
                pass

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def kill_televir_project_tree_sample(request):
    """
    kill all processes a sample, set queued to false
    """

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False}

        process_SGE = ProcessSched()
        user = request.user

        sample_id = int(request.POST["sample_id"])
        sample = PIProject_Sample.objects.get(id=int(sample_id))

        runs_params = ParameterSet.objects.filter(
            sample=sample,
            status__in=[
                ParameterSet.STATUS_RUNNING,
                ParameterSet.STATUS_QUEUED,
            ],
        )
        killed = 0

        for single_run_param in runs_params:
            try:  # kill process

                if single_run_param.status == ParameterSet.STATUS_RUNNING:
                    single_run_param.delete_run_data()
                
                single_run_param.status = ParameterSet.STATUS_KILLED
                single_run_param.save()

                runs = RunMain.objects.filter(
                    sample=sample, parameter_set=single_run_param,
                    status__in=[RunMain.STATUS_RUNNING, RunMain.STATUS_QUEUED]
                )
                for run in runs:
                    run.status = RunMain.STATUS_KILLED
                    run.save()

                process_SGE.kill_televir_process_controler_samples(
                    user.pk, sample.pk, single_run_param.leaf.pk
                )
                killed += 1

            except ProcessControler.DoesNotExist as e:
                print(e)
                print("ProcessControler.DoesNotExist")
                pass

            except Exception as e:
                import traceback
                traceback.print_exc()
                print(e)
                print("Exception")
                pass

            single_run_param.status = ParameterSet.STATUS_KILLED
            single_run_param.save()

        if killed > 0:
            data["is_deployed"] = True

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def kill_televir_project_focus(request):
    data = {"is_ok": False, "is_deployed": False}
    if request.headers.get("x-requested-with") == "XMLHttpRequest":

        process_SGE = ProcessSched()
        user = request.user
        from pathogen_identification.models import TelefluMapping
        teleflu_mapping_id = int(request.POST["teleflu_mapping_id"])
        teleflu_mapping = TelefluMapping.objects.get(id=int(teleflu_mapping_id))
        samples = TeleFluSample.objects.filter(teleflu_project=teleflu_mapping.teleflu_project)

        for sample in samples:
            project_sample = sample.televir_sample
            runs = RunMain.objects.filter(
                sample=project_sample, parameter_set__leaf = teleflu_mapping.leaf,
                status__in=[RunMain.STATUS_RUNNING, RunMain.STATUS_QUEUED, RunMain.STATUS_PREP]
            )
            for run in runs:

                
                try:
                    process_SGE.kill_televir_process_controler_samples(
                        user.pk, project_sample.pk, teleflu_mapping.leaf.pk
                    )
                    run.status = RunMain.STATUS_KILLED
                    run.save()
                except ProcessControler.DoesNotExist as e:
                    print(e)
                    print("ProcessControler.DoesNotExist")
                    import traceback
                    traceback.print_exc()
                    pass
                    
            data["is_ok"] = True

    return JsonResponse(data)



@login_required
@require_POST
def kill_televir_project_all_sample(request):
    """
    kill all processes a sample, set queued to false
    """
    data = {"is_ok": False, "is_deployed": False, "is_empty": True}
    if request.headers.get("x-requested-with") == "XMLHttpRequest":

        process_SGE = ProcessSched()
        user = request.user

        project_id = int(request.POST["project_id"])
        project = Projects.objects.get(id=int(project_id))
        sample_ids = get_project_checked_boxes(request, project_id)
        if len(sample_ids) == 0:
            samples= PIProject_Sample.objects.filter(
                project=project, is_deleted_in_file_system=False
            )
        else:
            samples = PIProject_Sample.objects.filter(
                project=project, is_deleted_in_file_system=False, pk__in=sample_ids
            )

        killed = 0

        for sample in samples:

            runs_params = ParameterSet.objects.filter(
                sample=sample,
                status__in=[
                    ParameterSet.STATUS_RUNNING,
                    ParameterSet.STATUS_QUEUED,
                ],
            )
            for single_run_param in runs_params:
                try:  # kill process

                    if single_run_param.status == ParameterSet.STATUS_RUNNING:
                        single_run_param.delete_run_data()
                    
                    single_run_param.status = ParameterSet.STATUS_KILLED
                    single_run_param.save()

                    runs = RunMain.objects.filter(
                        sample=sample, parameter_set=single_run_param,
                        status__in=[RunMain.STATUS_RUNNING, RunMain.STATUS_QUEUED]
                    )
                    for run in runs:
                        run.status = RunMain.STATUS_KILLED
                        run.save()

                    process_SGE.kill_televir_process_controler_samples(
                        user.pk, sample.pk, single_run_param.leaf.pk
                    )
                    killed += 1

                except ProcessControler.DoesNotExist as e:
                    print(e)
                    print("ProcessControler.DoesNotExist")
                    pass

                single_run_param.status = ParameterSet.STATUS_KILLED
                single_run_param.save()

        if killed > 0:
            data["is_empty"] = False

    data["is_ok"] = True
    return JsonResponse(data)


@login_required
@require_POST
def sort_report_projects(request):
    """
    sort report projects
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False}
        process_SGE = ProcessSched()
        samples = PIProject_Sample.objects.filter(
            project__pk=int(request.POST["project_id"])
        )

        project = Projects.objects.get(id=int(request.POST["project_id"]))
        samples = PIProject_Sample.objects.filter(project=project)
        report_layout_params = TelevirParameters.get_report_layout_params(
            project_pk=project.pk
        )
        try:
            for sample in samples:
                final_reports = FinalReport.objects.filter(sample=sample)

                report_sorter = ReportSorter(
                    sample, final_reports, report_layout_params, filter=True
                )

                if report_sorter.reports_available is False:
                    pass
                elif report_sorter.check_analyzed():
                    pass
                else:
                    taskID = process_SGE.set_submit_televir_sort_pisample_reports(
                        user=request.user,
                        pisample_pk=sample.pk,
                    )
                    data["is_deployed"] = True

        except Exception as e:
            print(e)
            return JsonResponse(data)

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def sort_report_sample(request):
    """
    sort report projects
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_deployed": False}
        process_SGE = ProcessSched()
        sample = PIProject_Sample.objects.get(pk=int(request.POST["sample_id"]))

        project = sample.project
        report_layout_params = TelevirParameters.get_report_layout_params(
            project_pk=project.pk
        )
        try:
            final_reports = FinalReport.objects.filter(sample=sample)

            report_sorter = ReportSorter(sample, final_reports, report_layout_params)

            if report_sorter.reports_available is False:
                pass
            elif report_sorter.check_analyzed():
                pass
            else:
                taskID = process_SGE.set_submit_televir_sort_pisample_reports(
                    user=request.user,
                    pisample_pk=sample.pk,
                )
                data["is_deployed"] = True

        except Exception as e:
            print(e)
            return JsonResponse(data)

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def create_insaflu_reference_from_filemap(request):
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "exists": False}

        ref_id = int(request.POST["ref_id"])
        user_id = int(request.POST["user_id"])
        user = User.objects.get(id=user_id)
        process_SGE = ProcessSched()

        try:
            reference = ReferenceSourceFileMap.objects.get(id=ref_id)
            accid = reference.reference_source.accid
            description = reference.description

            if check_user_reference_exists(
                description, accid, user_id
            ) or check_file_reference_submitted(ref_id=ref_id, user_id=user_id):
                data["is_ok"] = True
                data["exists"] = True
                return JsonResponse(data)
            # success = create_reference(ref_id, user_id)
            _ = process_SGE.set_submit_file_televir_teleflu_create(user, ref_id)

        except Exception as e:
            print(e)
            return JsonResponse(data)

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def add_references_to_sample(request):
    """
    add references to sample
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_error": False, "is_empty": False}
        sample_id = int(request.POST["sample_id"])
        sample = PIProject_Sample.objects.get(pk=sample_id)

        reference_id_list = request.POST.getlist("reference_ids[]")

        if len(reference_id_list) == 0:
            data["is_empty"] = True
            return JsonResponse(data)

        reference_id_list = [int(x) for x in reference_id_list]

        sample_reference_manager = SampleReferenceManager(sample)

        try:
            ref_sources = ReferenceSourceFileMap.objects.filter(
                pk__in=reference_id_list
            )

            for reference in ref_sources:

                sample_reference_manager.add_reference(reference)

        except Exception as e:
            print(e)
            data["is_error"] = True
            return JsonResponse(data)

        data = {"is_ok": True}
        return JsonResponse(data)


def inject_references(references: list, request):
    context = {}
    data = {}

    context["references_table"] = ReferenceSourceTable(references)

    template_table_html = os.path.join(
        BASE_DIR,
        "templates",
        "pathogen_identification/references_table_table_only.html",
    )
    template_table_html = "pathogen_identification/references_table_table_only.html"

    # render tamplate using context
    rendered_table = render_to_string(template_table_html, context, request=request)
    data["my_content"] = rendered_table
    data["references_count"] = len(references)
    data["is_empty"] = len(references) == 0

    return data


def _validate_teleflu_reference_selection(request, ref_ids_raw):
    """
    intent: Validate TeleFlu RawReference selection and return unique-by-accid references in selection order.
    constraints: ids must be non-empty valid integers resolving to existing RawReference rows in one project owned by request.user; duplicate accids keep the first selected reference.
    side-effects: reads RawReference and Projects relations.
    """
    if len(ref_ids_raw) == 0:
        return None, None, "is_empty"

    try:
        ref_ids = [int(x) for x in ref_ids_raw]
    except (TypeError, ValueError):
        return None, None, "is_error"

    try:
        refs_by_id = {
            ref.pk: ref
            for ref in RawReference.objects.filter(pk__in=ref_ids).select_related(
                "run__project", "run__project__owner"
            )
        }
        if any(ref_id not in refs_by_id for ref_id in ref_ids):
            return None, None, "is_error"
        refs = [refs_by_id[ref_id] for ref_id in ref_ids]
    except Exception as e:
        print(e)
        return None, None, "is_error"

    first_ref = refs[0]
    if first_ref.run is None or first_ref.run.project is None:
        return None, None, "is_error"

    project = first_ref.run.project
    if project.owner_id != request.user.id or any(
        ref.run is None or ref.run.project_id != project.pk for ref in refs
    ):
        return None, None, "is_error"

    unique_refs = []
    seen_accids = set()
    for ref in refs:
        accid = ref.accid
        if accid in seen_accids:
            continue
        seen_accids.add(accid)
        unique_refs.append(ref)

    if len(unique_refs) == 0:
        return None, None, "is_error"

    return unique_refs, project, None


def _validate_teleflu_reference_maps(request, map_ids_raw, selected_refs):
    """
    intent: Validate selected ReferenceSourceFileMap rows for TeleFlu merging.
    constraints: maps must be non-empty, good status, public or user-owned, readable on disk, cover every selected accid, and contain exactly one map per accid.
    side-effects: reads ReferenceSourceFileMap and source file metadata from disk.
    """
    if len(map_ids_raw) == 0:
        return None, "is_empty"

    try:
        map_ids = [int(x) for x in map_ids_raw]
    except (TypeError, ValueError):
        return None, "is_error"

    try:
        maps_by_id = {
            reference_map.pk: reference_map
            for reference_map in ReferenceSourceFileMap.objects.filter(
                pk__in=map_ids
            ).select_related(
                "reference_source", "reference_source_file"
            )
        }
        if any(map_id not in maps_by_id for map_id in map_ids):
            return None, "is_error"
        source_maps = [maps_by_id[map_id] for map_id in map_ids]
    except Exception as e:
        print(e)
        return None, "is_error"

    selected_accids = {ref.accid for ref in selected_refs}
    selected_map_accids = set()
    for reference_map in source_maps:
        if reference_map.status != ReferenceSourceFileMap.STATUS_GOOD:
            return None, "is_error"
        if (
            reference_map.reference_source is None
            or reference_map.reference_source.accid not in selected_accids
        ):
            return None, "is_error"
        accid = reference_map.reference_source.accid
        if accid in selected_map_accids:
            return None, "is_error"
        selected_map_accids.add(accid)

        source_file = reference_map.reference_source_file
        if source_file is None:
            return None, "is_error"
        if source_file.owner_id not in (None, request.user.id):
            return None, "is_error"
        filepath = source_file.filepath
        if not filepath or not os.path.exists(filepath):
            return None, "is_error"

    if selected_map_accids != selected_accids:
        return None, "is_error"

    return source_maps, None


@login_required
@csrf_protect
def get_teleflu_reference_maps(request):
    """
    intent: Return available ReferenceSourceFileMap rows and default reference description for the selected TeleFlu references.
    constraints: request must be XHR with non-empty valid ref_ids owned by request.user in one project; only good-status public/user-owned readable map files are returned.
    side-effects: reads RawReference, ReferenceSourceFileMap and source file metadata; renders a table HTML fragment.
    """
    data = {
        "is_ok": False,
        "is_error": False,
        "is_empty": False,
        "references_count": 0,
        "default_description": "",
        "my_content": "",
    }

    if request.headers.get("x-requested-with") != "XMLHttpRequest":
        data["is_error"] = True
        return JsonResponse(data, status=400)

    refs, project, error_key = _validate_teleflu_reference_selection(
        request, request.POST.getlist("ref_ids[]")
    )
    if error_key is not None:
        data[error_key] = True
        return JsonResponse(data)

    accids = [ref.accid for ref in refs if ref.accid]
    if len(accids) == 0:
        data["is_error"] = True
        return JsonResponse(data)

    try:
        maps = list(
            ReferenceSourceFileMap.objects.filter(
                reference_source__accid__in=accids,
                status=ReferenceSourceFileMap.STATUS_GOOD,
                reference_source_file__isnull=False,
            )
            .filter(
                Q(reference_source_file__owner__isnull=True)
                | Q(reference_source_file__owner=request.user)
            )
            .select_related("reference_source", "reference_source_file")
            .order_by(
                "reference_source__accid",
                "reference_source__description",
                "reference_source_file__file",
            )
        )
        maps = [
            reference_map
            for reference_map in maps
            if reference_map.reference_source_file is not None
            and reference_map.reference_source_file.filepath
            and os.path.exists(reference_map.reference_source_file.filepath)
        ]
    except Exception as e:
        print(e)
        data["is_error"] = True
        return JsonResponse(data)

    default_description = refs[0].description or refs[0].accid or ""
    data["default_description"] = default_description
    data["references_count"] = len(maps)

    if len(maps) == 0:
        data["is_empty"] = True
        return JsonResponse(data)

    try:
        data["my_content"] = render_to_string(
            "pathogen_identification/teleflu_reference_maps_table_only.html",
            {
                "reference_maps_table": TeleFluReferenceMapTable(maps),
                "references_count": len(maps),
            },
            request=request,
        )
    except Exception as e:
        print(e)
        data["is_error"] = True
        return JsonResponse(data)

    data["is_ok"] = True
    return JsonResponse(data)


@login_required
@csrf_protect
def create_teleflu_project(request):
    """
    intent: Create a TeleFlu project from selected references, selected reference maps and an optional reference description.
    constraints: request must be XHR; refs, maps and samples must belong to one project owned by request.user; every selected accid must have exactly one readable good-status map; description falls back to first reference description and is limited to 200 chars.
    side-effects: writes MetaReference/map rows, merged FASTA file, TeleFluProject and TeleFluSample rows inside a DB transaction.
    """
    data = {"is_ok": False, "is_error": False, "exists": False, "is_empty": False}

    if request.headers.get("x-requested-with") != "XMLHttpRequest":
        data["is_error"] = True
        return JsonResponse(data, status=400)

    refs, project, error_key = _validate_teleflu_reference_selection(
        request, request.POST.getlist("ref_ids[]")
    )
    if error_key is not None:
        data[error_key] = True
        return JsonResponse(data)

    source_maps, error_key = _validate_teleflu_reference_maps(
        request, request.POST.getlist("reference_map_ids[]"), refs
    )
    if error_key is not None:
        data[error_key] = True
        return JsonResponse(data)

    reference_description = (request.POST.get("reference_description") or "").strip()
    if reference_description == "":
        reference_description = refs[0].description or refs[0].accid or ""
    if len(reference_description) > 200:
        data["is_error"] = True
        return JsonResponse(data)

    def teleflu_project_name_from_refs(refs):
        date_now_str = datetime.now().strftime("%Y%m%d")
        if len(refs) == 0:
            return "teleflu_project"
        if len(refs) == 1:
            return f"televir_project_{refs[0].accid}_{date_now_str}"
        return f"televir_project_multiple_refs_{date_now_str}"

    def teleflu_project_description(refs):
        if len(refs) == 0:
            return "teleflu_project"
        if len(refs) == 1:
            return "single reference project"
        return "multiple references project"

    project_name = teleflu_project_name_from_refs(refs)

    sample_ids = get_project_checked_boxes(request, project.pk)
    valid_sample_ids = set(
        PIProject_Sample.objects.filter(
            pk__in=sample_ids, project=project, project__owner=request.user
        ).values_list("pk", flat=True)
    )
    if any(int(sample_id) not in valid_sample_ids for sample_id in sample_ids):
        data["is_error"] = True
        return JsonResponse(data)

    date = datetime.now()

    try:
        data["empty_content"] = inject_references_views(
            [], request, table_type="teleflu_reference"
        )["my_content"]

        with transaction.atomic():
            metareference = create_combined_reference_from_maps(
                refs,
                source_maps,
                project_name,
                description=reference_description,
            )

            if not metareference:
                data["is_error"] = True
                return JsonResponse(data)

            teleflu_project, created = TeleFluProject.objects.get_or_create(
                televir_project=project,
                name=project_name,
                raw_reference=metareference,
                is_deleted=False,
                defaults={
                    "last_change_date": date,
                    "description": teleflu_project_description(refs),
                },
            )

            if not created:
                data["exists"] = True

            for sample_id in sample_ids:
                TeleFluSample.objects.get_or_create(
                    teleflu_project=teleflu_project,
                    televir_sample_id=int(sample_id),
                )

            data["is_ok"] = True
            data["project_id"] = teleflu_project.pk
            data["project_name"] = teleflu_project.name

    except Exception as e:
        print(e)
        data["is_error"] = True
        return JsonResponse(data)

    return JsonResponse(data)


@login_required
@csrf_protect
def query_teleflu_projects(request):
    """
    query teleflu_projects
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {
            "is_ok": False,
            "is_error": False,
            "is_empty": False,
            "teleflu_data": [],
        }

        televir_project_id = int(request.GET["project_id"])

        ## TeleFlu Projects
        try:
            teleflu_projects = TeleFluProject.objects.filter(
                televir_project=televir_project_id, is_deleted=False
            ).order_by("-last_change_date")

            teleflu_data = []
            for tproj in teleflu_projects:

                tproject_data = {
                    "id": tproj.pk,
                    "samples": tproj.nsamples,
                    "ref_description": tproj.raw_reference.display_description,
                    "ref_accid": tproj.raw_reference.accids_str,
                    "ref_taxid": tproj.raw_reference.taxids_str,
                    "insaflu_project": False if tproj.insaflu_project is None else True,
                    "nworkflows": tproj.nworkflows,
                    "mapping_or_queued": tproj.mapping_or_queued,
                }
                print(tproj.mapping_or_queued)

                insaflu_project = tproj.insaflu_project
                if insaflu_project is None:
                    tproject_data["insaflu_project"] = "None"
                else:
                    count_not_finished = InsafluProjectSample.objects.filter(
                        project__id=insaflu_project.id,
                        is_deleted=False,
                        is_error=False,
                        is_finished=False,
                    ).count()

                    if count_not_finished == 0:
                        tproject_data["insaflu_project"] = "Finished"

                    else:
                        tproject_data["insaflu_project"] = "Processing"

                teleflu_data.append(tproject_data)

        except Exception as e:
            print(e)
            data["is_error"] = True
            return JsonResponse(data)

        if len(teleflu_data) == 0:
            data["is_empty"] = True
            return JsonResponse(data)

        data["teleflu_projects"] = teleflu_data
        data["is_ok"] = True

        return JsonResponse(data)


@login_required
@csrf_protect
def delete_teleflu_project(request):
    """
    delete teleflu project
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_error": False}

        try:
            teleflu_project_id = int(request.POST["project_id"])
            teleflu_project = TeleFluProject.objects.get(pk=teleflu_project_id)

            teleflu_project.is_deleted = True
            teleflu_project.save()

            data["is_ok"] = True

        except Exception as e:
            print(e)
            data["is_error"] = True

        return JsonResponse(data)


@login_required
@csrf_protect
def create_insaflu_project(request):
    """
    create insaflu project associated with teleflu map project"""
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_error": False, "exists": False}
        teleflu_project_id = int(request.POST["project_id"])
        teleflu_project = TeleFluProject.objects.get(pk=teleflu_project_id)
        process_SGE = ProcessSched()

        if teleflu_project.insaflu_project is not None:
            data["exists"] = True
            return JsonResponse(data)

        try:
            taskID = process_SGE.set_submit_televir_teleflu_project_create(
                user=request.user,
                project_pk=teleflu_project.pk,
            )
            data["is_ok"] = True
            return JsonResponse(data)
        except Exception as e:
            print(e)
            data["is_error"] = True
            return JsonResponse(data)


#########################################################################
##################### TELEVIR PROJECT TAGS ##############################
#########################################################################
from pathogen_identification.models import ProjectTag, ProjectTagAssignment


@csrf_protect
def get_user_tags(request):
    """
    intent: List the current user's active project tags with descriptions.
    constraints: Requires XMLHttpRequest; only returns tags owned by the requesting user with is_deleted=False.
    side-effects: none (read-only).
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "tags": []}

        user = request.user
        tags = ProjectTag.objects.filter(owner=user, is_deleted=False)

        for tag in tags:
            data["tags"].append(
                {"id": tag.id, "name": tag.name, "description": tag.description}
            )

        data["is_ok"] = True
        return JsonResponse(data)


@csrf_protect
def get_project_tags(request):
    """
    intent: List active tags assigned to an owned project with their descriptions.
    constraints: Requires XMLHttpRequest; project must belong to the requesting user; soft-deleted tags are excluded.
    side-effects: none (read-only).
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "tags": []}

        user = request.user
        project_id = int(request.POST.get("project_id", 0))
        project = Projects.objects.filter(pk=project_id, owner=user).first()

        if project:
            tags = ProjectTagAssignment.objects.filter(
                project=project, tag__is_deleted=False
            ).select_related("tag")
            for tag_assignment in tags:
                tag = tag_assignment.tag
                data["tags"].append(
                    {"id": tag.pk, "name": tag.name, "description": tag.description}
                )

            data["is_ok"] = True
        return JsonResponse(data)

@require_POST
@csrf_protect
def delete_project_tag(request):
    """
    intent: Soft-delete a project tag owned by the current user.
    constraints: Requires POST and XMLHttpRequest; tag must be owned by the requesting user and active.
    side-effects: Sets ProjectTag.is_deleted=True; existing assignments are left inert.
    """
    data = {"is_ok": False}
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        
        user = request.user
        tag_id = int(request.POST.get("tag_id", None))
        if tag_id is None:
            return JsonResponse(data)
        tag = ProjectTag.objects.filter(id=tag_id, owner=user, is_deleted=False).first()

        if tag:
            tag.is_deleted = True
            tag.save(update_fields=["is_deleted"])
            data["is_ok"] = True

    return JsonResponse(data)

@csrf_protect
def create_user_project_tag(request):
    """
    intent: Create an active project tag for the current user with a unique name per owner.
    constraints: Requires XMLHttpRequest; name is case-sensitively unique among the owner's active tags; blank names auto-generate the next free "Tag N".
    side-effects: Inserts a ProjectTag row; returns the created tag or an error message.
    """

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False}

        user = request.user
        tag_name = (request.POST.get("name") or "").strip()
        description = (request.POST.get("description") or "").strip()

        if tag_name == "":
            n = ProjectTag.objects.filter(owner=user, is_deleted=False).count() + 1
            while ProjectTag.objects.filter(
                owner=user, name=f"Tag {n}", is_deleted=False
            ).exists():
                n += 1
            tag_name = f"Tag {n}"

        if ProjectTag.objects.filter(
            owner=user, name=tag_name, is_deleted=False
        ).exists():
            data["error"] = f"Tag '{tag_name}' already exists"
            return JsonResponse(data)

        try:
            with transaction.atomic():
                tag = ProjectTag.objects.create(
                    name=tag_name, owner=user, description=description
                )
        except IntegrityError:
            data["error"] = f"Tag '{tag_name}' already exists"
            return JsonResponse(data)

        data["is_ok"] = True
        data["tag"] = {
            "id": tag.id,
            "name": tag.name,
            "description": tag.description,
        }

        return JsonResponse(data)


@csrf_protect
def possible_project_tags(request):
    """
    intent: List active tags owned by the user that are not yet assigned to an owned project.
    constraints: Requires XMLHttpRequest; project must belong to the requesting user.
    side-effects: none (read-only).
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "tags": []}
        user = request.user
        project_id = int(request.POST.get("project_id", 0))
        project = Projects.objects.filter(id=project_id, owner=user).first()

        if project:
            assigned_tags = ProjectTagAssignment.objects.filter(project=project).values_list("tag_id", flat=True)
            possible_tags = ProjectTag.objects.filter(owner=user, is_deleted=False).exclude(id__in=assigned_tags)

            for tag in possible_tags:
                data["tags"].append(
                    {"id": tag.id, "name": tag.name, "description": tag.description}
                )

            data["is_ok"] = True
        return JsonResponse(data)

@csrf_protect
def assign_tag_to_project(request):
    """
    intent: Idempotently assign an active tag to an owned project.
    constraints: Requires XMLHttpRequest; project and active tag must belong to the requesting user.
    side-effects: Inserts a ProjectTagAssignment only if the (tag, project) pair is absent.
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False}

        user = request.user
        project_id = int(request.POST.get("project_id", 0))
        tag_id = int(request.POST.get("tag_id", 0))

        project = Projects.objects.filter(id=project_id, owner=user).first()
        tag = ProjectTag.objects.filter(id=tag_id, owner=user, is_deleted=False).first()

        if project and tag:
            ProjectTagAssignment.objects.get_or_create(tag=tag, project=project)
            data["is_ok"] = True

        return JsonResponse(data)
    
@csrf_protect
def remove_tag_from_project(request):
    """
    Remove a tag from a project for the current user
    """
    data = {"is_ok": False}
    if request.headers.get("x-requested-with") == "XMLHttpRequest":

        user = request.user
        project_id = int(request.POST.get("project_id", 0))
        tag_id = int(request.POST.get("tag_id", 0))

        project = Projects.objects.filter(id=project_id, owner=user).first()
        tag = ProjectTag.objects.filter(id=tag_id, owner=user, is_deleted=False).first()

        if project and tag:
            ProjectTagAssignment.objects.filter(tag=tag, project=project).delete()
            data["is_ok"] = True

    return JsonResponse(data)

#########################################################################
################### TELEVIR TAXON DASHBOARD #############################
#########################################################################

@login_required
@csrf_protect
def search_taxon_dashboard(request):
    """
    intent: Search report descriptions or taxon names in the user's projects and return selectable taxa without calculating stats.
    constraints: Requires XMLHttpRequest; query parameter q is trimmed; mode is report_description (default) or taxon_name; results are scoped to the user's active projects/samples and optional validated ProjectTag.
    side-effects: none (read-only).
    """
    data = {"is_ok": False, "matches": []}
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        query = (request.GET.get("q") or "").strip()
        mode = (request.GET.get("mode") or "report_description").strip()
        if mode not in ("report_description", "taxon_name"):
            data["error"] = "Unknown search mode."
            return JsonResponse(data)
        try:
            project_tag_id = resolve_project_tag_id(
                request.user, request.GET.get("tag_id")
            )
            if mode == "taxon_name":
                matches = search_taxa_by_taxon_name(
                    request.user, query, project_tag_id=project_tag_id
                )
            else:
                matches = search_taxa_by_description(
                    request.user, query, project_tag_id=project_tag_id
                )
            data["matches"] = matches
            data["is_ok"] = True
        except ValueError as e:
            data["error"] = str(e)
        except Exception as e:
            print(e)
            data["error"] = "Could not search report descriptions or taxa."
    return JsonResponse(data)


@login_required
@csrf_protect
def get_taxon_dashboard(request):
    """
    intent: Calculate project, sample and historical-hit statistics for a selected taxon.
    constraints: Requires XMLHttpRequest and a non-empty taxid; data is scoped to the requesting user's active projects/samples and optional validated ProjectTag.
    side-effects: none (read-only).
    """
    data = {"is_ok": False}
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        taxid = (request.GET.get("taxid") or "").strip()
        if not taxid:
            data["error"] = "A taxon id is required."
            return JsonResponse(data)
        try:
            project_tag_id = resolve_project_tag_id(
                request.user, request.GET.get("tag_id")
            )
            data.update(
                build_taxon_dashboard(
                    request.user, taxid, project_tag_id=project_tag_id
                )
            )
            data["is_ok"] = True
        except ValueError as e:
            data["error"] = str(e)
        except Exception as e:
            print(e)
            data["error"] = "Could not load the taxon dashboard."
    return JsonResponse(data)

#########################################################################
##################### TELEVIR FOCUS FUNCTIONS (TELEFLU) #################
#########################################################################

@csrf_protect
def set_teleflu_check_box_values(request):
    """
    manage check boxes through ajax
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False}
        utils = Utils()
        if Constants.GET_CHECK_BOX_SINGLE in request.GET:
            data["is_ok"] = True
            for key in request.session.keys():
                if (
                    key.startswith(Constants.TELEFLU_CHECK_BOX)
                    and len(key.split("_")) == 4
                    and utils.is_integer(key.split("_")[3])
                ):
                    data[key] = request.session[key]
        ## change single status of a check_box_single
        elif Constants.GET_CHANGE_CHECK_BOX_SINGLE in request.GET:
            data["is_ok"] = True
            key_name = "{}_{}".format(
                Constants.TELEFLU_CHECK_BOX, request.GET.get(Constants.CHECK_BOX_VALUE)
            )
            for key in request.session.keys():
                if (
                    key.startswith(Constants.TELEFLU_CHECK_BOX)
                    and len(key.split("_")) == 4
                    and utils.is_integer(key.split("_")[3])
                ):
                    if request.session[key]:
                        data[key] = False
                    if key == key_name:
                        request.session[key] = utils.str2bool(
                            request.GET.get(Constants.GET_CHANGE_CHECK_BOX_SINGLE)
                        )
                    else:
                        request.session[key] = False

        return JsonResponse(data)




@login_required
@require_POST
def add_teleflu_sample(request):
    """add samples to teleflu_project"""

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {
            "is_ok": False,
            "is_error": False,
            "is_empty": False,
            "not_added": False,
        }

        ref_id = int(request.POST["teleflu_id"])

        teleflu_project = TeleFluProject.objects.get(pk=ref_id)
        sample_ids = get_project_checked_boxes(
            request, teleflu_project.televir_project.pk
        )
        if len(sample_ids) == 0:
            data["is_empty"] = True
            return JsonResponse(data)

        added = 0

        for sample_id in sample_ids:

            sample = PIProject_Sample.objects.get(pk=int(sample_id))

            try:
                TeleFluSample.objects.get(
                    teleflu_project=teleflu_project,
                    televir_sample=sample,
                )
            except TeleFluSample.DoesNotExist:

                TeleFluSample.objects.create(
                    teleflu_project=teleflu_project,
                    televir_sample=sample,
                )

            added += 1

        if added == 0:
            data["not_added"] = True
            return JsonResponse(data)
        else:
            data["added"] = True

        data["is_ok"] = True
        return JsonResponse(data)


@login_required
@require_POST
def add_teleflu_mapping_workflow(request):
    """
    create mapping workflow for teleflu project
    """

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False}
        project_id = int(request.POST["project_id"])
        leaf_id = int(request.POST["leaf_id"])

        project = TeleFluProject.objects.get(pk=project_id)
        leaf = SoftwareTreeNode.objects.get(pk=leaf_id)

        try:
            TelefluMapping.objects.get(
                teleflu_project=project,
                leaf=leaf,
            )

            data["exists"] = True

        except TelefluMapping.DoesNotExist:
            TelefluMapping.objects.create(
                teleflu_project=project,
                leaf=leaf,
            )
            data["is_ok"] = True

        except Exception as e:
            print(e)
            data["is_ok"] = False

        return JsonResponse(data)


############
# TELEFLU


def excise_paths_leaf_last(string_with_paths: str):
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

from pathogen_identification.utilities.utilities_views import teleflu_node_info


@login_required
def load_teleflu_workflows(request):
    """
    load teleflu workflows
    """
    data = {"is_ok": False, "mapping_workflows": []}

    if request.headers.get("x-requested-with") == "XMLHttpRequest":

        teleflu_project_pk = int(request.GET["project_id"])

        utils_manager = Utils_Manager()
        from pathogen_identification.models import TeleFluMappingExcized
        mappings = TelefluMapping.objects.filter(teleflu_project__pk=teleflu_project_pk)
        teleflu_project = TeleFluProject.objects.get(pk=teleflu_project_pk)
        mapping_workflows = []
        existing_mapping_pks = []
        
        try:
            for mapping in mappings:
                if mapping.leaf is None:
                    continue

                params_df = utils_manager.get_leaf_parameters(mapping.leaf)
                node_info = teleflu_node_info(params_df, mapping.leaf)
                excision_success = TeleFluMappingExcized.objects.filter(teleflu_mapping=mapping, is_successful=True).exists()
                node_info["excision_success"] = excision_success
                

                samples_mapped = mapping.mapped_samples
                samples_stacked = mapping.stacked_samples_televir
                node_info["running_or_queued"] = mapping.queued_or_running_mappings_exist
                node_info["pk"] = mapping.pk
                node_info["samples_stacked"] = samples_stacked.count()
                node_info["samples_to_stack"] = samples_mapped.exclude(
                    pk__in=samples_stacked.values_list("pk", flat=True)
                ).exists()

                sample_summary, mapped_samples, mapped_success = mapping.sample_summary

                mapped_fail = mapped_samples - mapped_success

                node_info["samples_mapped"] = samples_mapped.count()
                node_info["mapped_success"] = mapped_success
                node_info["mapped_fail"] = mapped_fail
                node_info["left_to_map"] = (
                    teleflu_project.nsamples - mapped_success - mapped_fail
                ) > 0

                node_info["sample_summary"] = sample_summary
                existing_mapping_pks.append(mapping.leaf.pk)
                node_info["stacked_html_exists"] = os.path.exists(
                    mapping.mapping_igv_report
                )
                node_info["stacked_html"] = mapping.mapping_igv_report.replace(
                    "/insaflu_web/INSaFLU", ""
                )

                node_info["stacked_variants_vcf"] = mapping.variants_vcf_media_path

                mapping_workflows.append(node_info)

            data["mapping_workflows"] = mapping_workflows
            data["is_ok"] = True
            data["teleflu_project_pk"] = teleflu_project_pk
            data["project_nsamples"] = teleflu_project.nsamples

            return JsonResponse(data)
        except Exception as e:
            print(e)
            import traceback
            traceback.print_exc()
            data["is_ok"] = False 


    return JsonResponse(data)


@login_required
@require_POST
def map_teleflu_workflow_samples(request):
    data = {"is_ok": False, "is_error": False, "is_empty": False}

    if request.headers.get("x-requested-with") == "XMLHttpRequest":

        data = {"is_ok": False, "is_error": False, "is_empty": False}
        project_id = int(request.POST["project_id"])
        workflow_id = int(request.POST["workflow_id"])

        teleflu_project = TeleFluProject.objects.get(pk=project_id)
        teleflu_samples = TeleFluSample.objects.filter(teleflu_project=teleflu_project)
        teleflu_mapping = TelefluMapping.objects.get(pk=workflow_id)
        workflow_leaf = teleflu_mapping.leaf
        user = request.user

        mapping = TelefluMapping.objects.get(
            leaf=workflow_leaf, teleflu_project=teleflu_project
        )

        samples_to_map = teleflu_samples.exclude(
            televir_sample__in=mapping.mapped_samples
        )

        references_to_map = teleflu_project.raw_reference.references
        process_SGE = ProcessSched()

        if len(samples_to_map) == 0:
            data["is_empty"] = True
            return JsonResponse(data)

        deployed = 0
        for sample in samples_to_map:
            reference_manager = SampleReferenceManager(sample.televir_sample)
            mapping_run = reference_manager.mapping_request_run_from_leaf(workflow_leaf)
            for reference in references_to_map:
                reference.pk = None
                reference.run = mapping_run
                reference.save()

            taskID = process_SGE.set_submit_televir_sample_metagenomics(
                user=user,
                sample_pk=sample.televir_sample.pk,
                leaf_pk=workflow_leaf.pk,
                mapping_request=True,
                map_run_pk=mapping_run.pk,
            )
            deployed += 1

        if deployed == 0:
            data["is_error"] = True
            return JsonResponse(data)

        data["is_ok"] = True
    return JsonResponse(data)


@login_required
@csrf_protect
def stack_igv_teleflu_workflow(request):
    """
    create insaflu project associated with teleflu map project"""

    data = {"is_ok": False, "is_error": False, "exists": False, "running": False}

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        teleflu_project_id = int(request.POST["project_id"])
        mapping_id = int(request.POST["workflow_id"])

        try:
            teleflu_mapping = TelefluMapping.objects.get(
                pk=mapping_id,
            )

        except TelefluMapping.DoesNotExist:
            data["is_error"] = True
            return JsonResponse(data)

        process_SGE = ProcessSched()
        process_controler = ProcessControler()

        if ProcessControler.objects.filter(
            owner=request.user,
            name=process_controler.get_name_televir_teleflu_igv_stack(
                teleflu_mapping_id=mapping_id,
            ),
            is_running=True,
        ).exists():
            data["running"] = True

            return JsonResponse(data)

        try:
            process_SGE.set_submit_teleflu_map(
                user=request.user,
                leaf_pk=teleflu_mapping.leaf.pk,
                project_pk=teleflu_project_id,
            )
            data["is_ok"] = True

        except Exception as e:
            print(e)
            data["is_error"] = True

    return JsonResponse(data)


@login_required
@require_POST
def add_references_all_samples(request):
    """
    add references to sample
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_error": False, "is_empty": False}
        project_id = int(request.POST["ref_id"])
        project = Projects.objects.get(pk=project_id)
        samples = PIProject_Sample.objects.filter(project=project)

        reference_id_list = request.POST.getlist("reference_ids[]")
        data["empty_content"] = inject_references([], request)["my_content"]
        if len(reference_id_list) == 0:
            data["is_empty"] = True
            return JsonResponse(data)

        reference_id_list = [int(x) for x in reference_id_list]

        references_existing = []

        try:
            ref_sources = ReferenceSourceFileMap.objects.filter(
                pk__in=reference_id_list
            )
            for sample in samples:
                sample_reference_manager = SampleReferenceManager(sample)
                sample_id = sample.pk

                for reference in ref_sources:
                    if RawReference.objects.filter(
                        accid=reference.accid,
                        run__sample__pk=sample_id,
                        run__run_type=RunMain.RUN_TYPE_STORAGE,
                    ).exists():
                        references_existing.append(reference.accid)
                        continue

                    # truncate reference description: max 150 characters
                    sample_reference_manager.add_reference(reference)

        except Exception as e:
            print(e)
            data["is_error"] = True
            return JsonResponse(data)

        data["is_ok"] = True

        return JsonResponse(data)


@login_required
@require_POST
def remove_added_reference(request):
    """
    remove added reference
    """

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_error": False}

        reference_id = int(request.POST["reference_id"])
        sample_id = int(request.POST["sample_id"])

        try:
            reference = RawReference.objects.get(pk=reference_id)
            reference.delete()
        except Exception as e:
            print(e)
            data["is_error"] = True
            return JsonResponse(data)

        query_set_added_manual = RawReference.objects.filter(
            run__sample__pk=sample_id, run__run_type=RunMain.RUN_TYPE_STORAGE
        )

        context = inject__added_references(query_set_added_manual, request)
        data["added_references"] = context["my_content"]
        data["is_empty"] = query_set_added_manual.count() == 0

        data = {"is_ok": True}
        return JsonResponse(data)

    return JsonResponse({"is_ok": False})


@login_required
@require_POST
def deploy_televir_map(request):
    """
    prepare data for deployment of pathogen identification.
    """
    data = {"is_ok": False, "is_deployed": False}
    if request.headers.get("x-requested-with") == "XMLHttpRequest":

        process_SGE = ProcessSched()
        user = request.user

        reference_id = int(request.POST["reference_id"])
        project_id = int(request.POST["project_id"])

        reference = RawReference.objects.get(pk=reference_id)
        project = Projects.objects.get(pk=project_id)

        if reference.run is None:
            data["is_error"] = True
            data["message"] = "Reference has no associated run."
            return JsonResponse(data)
        
        sample = reference.run.sample

        if sample is None:
            data["is_error"] = True
            data["message"] = "Reference has no associated sample."
            return JsonResponse(data) 
        
        software_utils = SoftwareTreeUtils(user, project, sample)
        reference_manager = SampleReferenceManager(sample)
        runs_to_deploy, _ = (
            software_utils.check_runs_to_submit_mapping_only(sample)
        )

        for leaf in runs_to_deploy[sample]:
            run = reference_manager.mapping_request_run_from_leaf(leaf)
            if run is None:
                continue
            reference.status = RawReference.STATUS_MAPPING_REQUESTED
            reference.save()
            reference.pk = None
            reference.run = run
            reference.save()
            
            taskID = process_SGE.set_submit_televir_sample_metagenomics(
                user=user,
                sample_pk=sample.pk,
                leaf_pk=leaf.pk,
                mapping_request=True,
                map_run_pk=run.pk,
            )

            data["is_deployed"] = True
    

        #taskID = process_SGE.set_submit_televir_map(
        #    user, reference_pk=reference_id, project_pk=project_id
        #)

        data["is_ok"] = True

    return JsonResponse(data)


#######################################################################
####################################################################### PANELS


def check_metadata_table_clean(metadata_table_file) -> Optional[pd.DataFrame]:
    """
    check metadata table
    """

    metadata_table = metadata_table_file.read().decode("utf-8")
    ### determine line terminator
    lineterminator = "\n"
    if "\r\n" in metadata_table:
        lineterminator = "\r\n"

    metadata_table = metadata_table.split(lineterminator)
    file_extention = os.path.splitext(metadata_table_file.name)[1]

    sep = "\t" if file_extention == ".tsv" else ","
    # check for the line terminator

    metadata_table = [x.split(sep) for x in metadata_table]
    metadata_table = [x for x in metadata_table if len(x) > 1]

    try:
        metadata_table = pd.DataFrame(metadata_table[1:], columns=metadata_table[0])

    except Exception as e:
        print(e)
        return None

    if len(metadata_table) == 0:
        return None
    return metadata_table


def check_table_columns(metadata_table):

    if "Accession ID" not in metadata_table.columns:
        return False

    if "TaxID" not in metadata_table.columns:
        return False

    return True


@login_required
@require_POST
def check_panel_upload_clean(request):
    """
    check if fasta and metadata coherent.
    """

    if request.headers.get("x-requested-with") == "XMLHttpRequest":

        data = {
            "is_ok": False,
            "is_error": False,
            "error_message": "",
            "summary": "",
            "success": "",
            "log": [],
            "pass": False,
        }

        description = request.POST.get("description", "").strip()

        if request.FILES.get("metadata", None) is None:
            data["is_error"] = True
            data["error_message"] = "Metadata file is empty."
            return JsonResponse(data)

        if request.FILES.get("fasta_file", None) is None:
            data["is_error"] = True
            data["error_message"] = "Fasta file is empty."
            return JsonResponse(data)

        data[Constants.SEQUENCES_TO_PASS] = []
        software = Software()
        utils = Utils()

        # name = request.POST.get("name", "").strip()
        reference_metadata_table_file = request.FILES.get("metadata", None)
        reference_fasta_file = request.FILES.get("fasta_file", None)

        try:
            ReferenceSourceFile.objects.get(
                file=reference_fasta_file.name, owner=request.user, is_deleted=False
            )

            data["is_error"] = True
            data["error_message"] = "Fasta file already exists."
            return JsonResponse(data)
        except ReferenceSourceFile.DoesNotExist:
            pass
        except ReferenceSourceFile.MultipleObjectsReturned:
            data["is_error"] = True
            data["error_message"] = "Fasta file already exists."
            return JsonResponse(data)

        if os.path.splitext(reference_metadata_table_file.name)[1] not in [
            ".tsv",
            ".csv",
        ]:
            data["is_error"] = True
            data["error_message"] = "Metadata file must be in tsv or csv format."
            return JsonResponse(data)

        if os.path.splitext(reference_fasta_file.name)[1] not in [".fasta", ".fa"]:
            data["is_error"] = True
            data["error_message"] = (
                "Fasta file must be in fasta (.fa or .fasta) format."
            )
            return JsonResponse(data)

        reference_metadata_table = pd.DataFrame(
            columns=["accid", "taxid", "description"]
        )

        if reference_metadata_table is None:
            data["is_error"] = True
            data["error_message"] = "Metadata table is empty."
            return JsonResponse(data)

        reference_metadata_table = check_metadata_table_clean(
            reference_metadata_table_file
        )

        if check_table_columns(reference_metadata_table) is False:
            data["is_error"] = True
            data["error_message"] = "Metadata table has not the right columns."
            return JsonResponse(data)

        error_message = ""
        data["error_message"] = ""

        if "Description" not in reference_metadata_table.columns:
            description_ref = f"Panel reference"
            if description != "":
                description_ref = description_ref + f" - {description}"
            reference_metadata_table["Description"] = description_ref
            error_message = "Description column not found. Added default description."

        ### testing file names
        ## testing fasta
        some_error_in_files = False
        reference_fasta_temp_file_name = NamedTemporaryFile(
            prefix="flu_fa_", delete=False
        )
        try:
            file_data = reference_fasta_file.read()
            reference_fasta_temp_file_name.write(file_data)
            reference_fasta_temp_file_name.flush()
            reference_fasta_temp_file_name.close()
            software.dos_2_unix(reference_fasta_temp_file_name.name)
            data["temp_file"] = reference_fasta_temp_file_name.name
        except Exception as e:
            some_error_in_files = True
            error_message = "Error in the fasta file"
            data["is_error"] = True
            return JsonResponse(data)

        try:
            number_locus = utils.is_fasta(reference_fasta_temp_file_name.name)
            data["log"].append("Number of sequences in fasta: {}".format(number_locus))

            ## test the max numbers
            if number_locus > Constants.MAX_SEQUENCES_FROM_CONTIGS_FASTA:
                error_message = "Max allow number of contigs in Multi-Fasta: {}".format(
                    Constants.MAX_SEQUENCES_FROM_CONTIGS_FASTA
                )
                some_error_in_files = True

            total_length_fasta = utils.get_total_length_fasta(
                reference_fasta_temp_file_name.name
            )

            data["log"].append(
                "\nTotal length of the sequences in fasta: {}".format(
                    total_length_fasta
                )
            )

            if (
                not some_error_in_files
                and total_length_fasta > PICS.MAX_LENGTH_SEQUENCE_TOTAL_REFERENCE_FASTA
            ):
                some_error_in_files = True
                error_message = (
                    "The max sum length of the sequences in fasta: {}".format(
                        PICS.MAX_LENGTH_SEQUENCE_TOTAL_REFERENCE_FASTA
                    )
                )
                data["is_error"] = True
                data["error_message"] = error_message
                return JsonResponse(data)

            n_seq_name_bigger_than = utils.get_number_seqs_names_bigger_than(
                reference_fasta_temp_file_name.name,
                Constants.MAX_LENGTH_CONTIGS_SEQ_NAME,
                0,
            )

            if not some_error_in_files and n_seq_name_bigger_than > 0:
                some_error_in_files = True
                if n_seq_name_bigger_than == 1:
                    error_message = "There is one sequence name length bigger than {0}. The max. length name is {0}.".format(
                        Constants.MAX_LENGTH_CONTIGS_SEQ_NAME
                    )
                else:
                    error_message = "There are {0} sequences with name length bigger than {1}. The max. length name is {1}.".format(
                        n_seq_name_bigger_than,
                        Constants.MAX_LENGTH_CONTIGS_SEQ_NAME,
                    )

            ## if some errors in the files, fasta or genBank, return
            if some_error_in_files:
                data["is_error"] = True
                data["error_message"] = error_message
                return data

            ### check if there all seq names are present in the database yet
            b_pass = False
            vect_error, vect_fail_seqs, vect_pass_seqs = [], [], []
            dict_names = {}
            retained_rows = []
            already_existing_ids = []
            with open(reference_fasta_temp_file_name.name) as handle_in:
                for record in SeqIO.parse(handle_in, "fasta"):

                    if record.id in reference_metadata_table["Accession ID"].values:
                        dict_names[record.id] = 1
                    if (
                        len(reference_metadata_table)
                    ) > 0 and not record.id in reference_metadata_table[
                        "Accession ID"
                    ].values:
                        vect_fail_seqs.append(record.id)
                        vect_error.append(
                            f"Sequence name '{record.id}' does not have match in the metadata table."
                        )
                        continue

                    ## try to upload
                    referrence_exists = ReferenceSourceFileMap.objects.filter(
                        reference_source__accid__iexact=record.id,
                        reference_source_file__owner=request.user,
                    ).exists()
                    if referrence_exists:
                        already_existing_ids.append(record.id)

                    record_metadata = reference_metadata_table[
                        reference_metadata_table["Accession ID"] == record.id
                    ]

                    retained_rows = retained_rows + [record_metadata]
                    vect_pass_seqs.append(record.id)
                    b_pass = True

            ## if none of them pass throw an error
            error_message = ""
            data["log"].append(
                (
                    f"\n {len(vect_pass_seqs)} sequence(s) name(s) found in metadata table."
                )
            )
            if len(vect_pass_seqs) > 0:
                data["pass"] = True
                retained_rows = pd.concat(retained_rows)
                taxid_count = retained_rows["TaxID"].value_counts()
                accid_count = retained_rows["Accession ID"].value_counts()

                data["log"].append(f"\n {len(taxid_count)} taxid(s).")
                data["log"].append(f"\n {len(accid_count)} accid(s).")

            if not b_pass:
                some_error_in_files = True
                if len(reference_metadata_table) > 0 and len(vect_pass_seqs) == 0:
                    error_message = (
                        "None of these names: '{}' match to the sequences names".format(
                            "', '".join(reference_metadata_table["Accession ID"].values)
                        )
                    )
                    data["error_message"] = error_message
                    data["is_error"] = True
                    return JsonResponse(data)

                for message in vect_error:
                    error_message += message + " "

                    data["log"].append(f"\n{error_message}")
                    data["is_error"] = True
            else:
                ## if empty load all
                data[Constants.SEQUENCES_TO_PASS] = vect_pass_seqs

            if len(already_existing_ids) > 0:
                data["log"].append(
                    f"\n{len(already_existing_ids)} sequences already exist in the database."
                )
                data["log"].append(f"\n{', '.join(already_existing_ids)}")
            ### some sequences names suggested are not present in the file
            vect_fail_seqs = [key for key in dict_names if dict_names[key] == 0]
            if len(vect_fail_seqs) > 0:
                error_message += (
                    "Sequences names '{}' does not have match in the file".format(
                        ", '".join(vect_fail_seqs)
                    )
                )
        except Exception as e:
            print(e)
            some_error_in_files = True
            error_message = "Error in parsing fasta file"
            data["error_message"] = error_message
            data["is_error"] = True
            return JsonResponse(data)

        data["is_ok"] = True
        ## remove temp files
        os.unlink(reference_fasta_temp_file_name.name)
        return JsonResponse(data)


from pathogen_identification.models import ReferenceSourceFile


@login_required
@require_POST
def delete_reference_file(request):
    """
    delete reference panel
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False, "is_error": False, "message": ""}
        panel_id = int(request.POST["file_id"])
        try:
            panel = ReferenceSourceFile.objects.get(pk=panel_id)
            panel.is_deleted = True
            panel.save()
            data["is_ok"] = True
            return JsonResponse(data)
        except Exception as e:
            print(e)
            data["is_ok"] = False
            data["message"] = "Error deleting the file"
            return JsonResponse(data)


@login_required
@require_POST
def set_sample_reports_control(request):
    """
    set sample reports control
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False}
        data["set_control"] = False
        sample_id = int(request.POST["sample_id"])
        try:
            sample = PIProject_Sample.objects.get(pk=int(sample_id))

            sample_control_flag = False if sample.is_control else True

            sample_reports = FinalReport.objects.filter(sample=sample)
            for report in sample_reports:
                report.control_flag = FinalReport.CONTROL_FLAG_NONE

                report.save()

            sample.is_control = sample_control_flag
            sample.save()

            set_control_reports(sample.project.pk)

            data["is_ok"] = True
            data["set_control"] = sample_control_flag
            return JsonResponse(data)

        except Exception as e:
            print(e)
            data["is_ok"] = False
            return JsonResponse(data)


@csrf_protect
def create_reference_panel(request):
    """
    create a reference panel"""
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        user = request.user
        name = request.POST.get("name")
        icon = request.POST.get("icon", "")

        try:
            ReferencePanel.objects.get(
                name=name,
                owner=user,
                is_deleted=False,
                icon=icon,
                panel_type=ReferencePanel.PANEL_TYPE_MAIN,
            )
        except ReferencePanel.DoesNotExist:
            ReferencePanel.objects.create(
                name=name,
                owner=user,
                icon=icon,
            )

        return JsonResponse({"is_ok": True})

    return JsonResponse({"is_ok": False})


@csrf_protect
def add_references_to_panel(request):
    """
    add references to panel"""
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        panel_id = int(request.POST.get("ref_id"))
        panel = ReferencePanel.objects.get(pk=panel_id)

        reference_ids = request.POST.getlist("reference_ids[]")
        already_added = []
        for reference_id in reference_ids:
            if panel.references_count >= PICS.MAX_REFERENCES_PANEL:
                return JsonResponse(
                    {"is_full": True, "max_references": PICS.MAX_REFERENCES_PANEL}
                )
            try:
                reference = ReferenceSourceFileMap.objects.get(pk=int(reference_id))
                description = reference.description
                if RawReference.objects.filter(
                    accid=reference.reference_source.accid, panel=panel
                ).exists():
                    already_added.append(reference.reference_source.accid)
                    continue

                if description is None:
                    description = ""

                if len(description) > 200:
                    description = description[:200]

                _ = RawReference.objects.create(
                    accid=reference.reference_source.accid,
                    taxid=reference.reference_source.taxid,
                    description=description,
                    panel=panel,
                )
            except Exception as e:
                print(e)
                return JsonResponse({"is_ok": False})

        return JsonResponse({"is_ok": True})

    return JsonResponse({"is_ok": False})


@csrf_protect
def add_file_to_panel(request):
    """
    add references to panel"""
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        panel_id = int(request.POST.get("panel_id"))
        file_id = int(request.POST.get("file_id"))

        panel = ReferencePanel.objects.get(pk=panel_id)
        file = ReferenceSourceFile.objects.get(pk=file_id)
        refs = ReferenceSourceFileMap.objects.filter(
            reference_source_file=file
        ).distinct()

        try:
            for reference in refs:
                if panel.references_count >= PICS.MAX_REFERENCES_PANEL:
                    return JsonResponse(
                        {
                            "is_full": True,
                            "max_references": PICS.MAX_REFERENCES_PANEL,
                            "is_ok": True,
                        }
                    )

                if RawReference.objects.filter(
                    accid=reference.reference_source.accid, panel=panel
                ).exists():
                    continue

                RawReference.objects.create(
                    accid=reference.reference_source.accid,
                    taxid=reference.reference_source.taxid,
                    description=reference.reference_source.description,
                    panel=panel,
                )
        except Exception as e:
            print(e)
            return JsonResponse({"is_ok": False})

        return JsonResponse({"is_ok": True})

    return JsonResponse({"is_ok": False})


@csrf_protect
def get_panels(request):
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        user = request.user
        panels = ReferencePanel.objects.filter(
            owner=user,
            is_deleted=False,
            project_sample=None,
            panel_type=ReferencePanel.PANEL_TYPE_MAIN,
        ).order_by("-creation_date")
        panel_data = [
            {
                "id": panel.pk,
                "name": panel.name,
                "references_count": panel.references_count,
                "icon": panel.icon,
            }
            for panel in panels
        ]

        data = {
            "is_ok": True,
            "panels": panel_data,
        }

        return JsonResponse(data)

    return JsonResponse({"is_ok": False})


@csrf_protect
def remove_panel_reference(request):
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        panel_id = int(request.POST.get("panel_id"))
        reference_id = int(request.POST.get("reference_id"))

        reference = RawReference.objects.get(pk=reference_id)

        reference.panel = None
        reference.save()

        return JsonResponse({"is_ok": True})

    return JsonResponse({"is_ok": False})


@csrf_protect
def delete_reference_panel(request):
    """
    delete a panel"""

    if request.headers.get("x-requested-with") == "XMLHttpRequest":

        panel_id = int(request.POST.get("panel_id"))
        panel = ReferencePanel.objects.get(pk=panel_id)
        panel.is_deleted = True
        panel.save()

        return JsonResponse({"is_ok": True})

    return JsonResponse({"is_ok": False})


@csrf_protect
def get_panel_references(request):
    """
    get panel references"""
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        user = request.user
        name = request.GET.get("name")
        panel_id = request.GET.get("panel_id")

        panel = ReferencePanel.objects.get(pk=panel_id)

        references = RawReference.objects.filter(panel=panel)

        data = {
            "is_ok": True,
            "references": list(
                references.values("id", "taxid", "accid", "description")
            ),
            "panel_name": panel.name,
        }

        return JsonResponse(data)

    return JsonResponse({"is_ok": False})


@csrf_protect
def add_panels_to_sample(request):
    """
    add panels to sample"""
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        sample_id = int(request.POST.get("sample_id"))
        panel_ids = request.POST.getlist("panel_ids[]")

        sample = PIProject_Sample.objects.get(pk=sample_id)

        for panel_id in panel_ids:
            sample.add_panel(int(panel_id))

        return JsonResponse({"is_ok": True})

    return JsonResponse({"is_ok": False})


@csrf_protect
def add_panels_to_project(request):
    """
    add panels to sample"""
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        project_id = int(request.POST.get("project_id"))
        panel_ids = request.POST.getlist("panel_ids[]")

        samples = PIProject_Sample.objects.filter(project__pk=project_id)

        for panel_id in panel_ids:
            for sample in samples:
                sample.add_panel(int(panel_id))

        return JsonResponse({"is_ok": True})

    return JsonResponse({"is_ok": False})


@csrf_protect
def remove_sample_panel(request):
    """
    remove sample panel"""

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        panel_id = int(request.POST.get("panel_id"))
        sample_id = int(request.POST.get("sample_id"))
        sample = PIProject_Sample.objects.get(pk=sample_id)
        sample.remove_panel(panel_id)

        return JsonResponse({"is_ok": True})

    return JsonResponse({"is_ok": False})


@csrf_protect
def get_sample_panels(request):
    """
    get sample panels"""
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        sample_id = request.GET.get("sample_id")

        sample = PIProject_Sample.objects.get(pk=sample_id)

        panels = sample.panels_added

        panel_data = [
            {
                "id": panel.pk,
                "name": panel.name,
                "references_count": panel.references_count,
                "icon": panel.icon,
            }
            for panel in panels
        ]
        data = {"is_ok": True, "panels": panel_data}

        return JsonResponse(data)

    return JsonResponse({"is_ok": False})


def get_sample_panel_suggestions(request):
    """
    get sample panel updates"""
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        user = request.user
        sample_id = request.GET.get("sample_id")

        sample = PIProject_Sample.objects.get(pk=sample_id)

        panels_sample = sample.panels_added

        panels_global_names = panels_sample.values_list("pk", flat=True)
        panels_suggest = ReferencePanel.objects.filter(
            project_sample=None,
            is_deleted=False,
            panel_type=ReferencePanel.PANEL_TYPE_MAIN,
            owner__in=[user, None],
        ).exclude(pk__in=panels_global_names)

        panel_data = [
            {
                "id": panel.id,
                "name": panel.name,
                "references_count": panel.references_count,
                "icon": panel.icon,
            }
            for panel in panels_suggest
        ]
        data = {"is_ok": True, "panels": panel_data}

        return JsonResponse(data)

    return JsonResponse({"is_ok": False})


def get_project_panel_suggestions(request):
    """
    get sample panel updates"""
    if request.headers.get("x-requested-with") == "XMLHttpRequest":

        owner = request.user

        panels_suggest = ReferencePanel.objects.filter(
            project_sample=None,
            is_deleted=False,
            panel_type=ReferencePanel.PANEL_TYPE_MAIN,
            owner__in=[owner, None],
        )

        panel_data = [
            {
                "id": panel.id,
                "name": panel.name,
                "references_count": panel.references_count,
                "icon": panel.icon,
            }
            for panel in panels_suggest
        ]
        data = {"is_ok": True, "panels": panel_data}

        return JsonResponse(data)

    return JsonResponse({"is_ok": False})


@csrf_protect
def validate_project_name(request):
    """
    test if exist this project name
    """
    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        project_name = request.GET.get("project_name")

        data = {
            "is_taken": Projects.objects.filter(
                name__iexact=project_name,
                is_deleted=False,
                owner__username=request.user.username,
            ).exists()
        }

        ## check if name has spaces:
        if " " in project_name:
            data["has_spaces"] = True
            data["error_message"] = _("Spaces are not allowed in the project name.")

        ## check if name has special characters:
        if not project_name.replace("_", "").isalnum():
            data["has_special_characters"] = True
            data["error_message"] = _(
                "Special characters are not allowed in the project name."
            )

        if data["is_taken"]:
            data["error_message"] = _("Exists a project with this name.")

        return JsonResponse(data)


@csrf_protect
def IGV_display(request):
    """display python plotly app"""

    if request.headers.get("x-requested-with") == "XMLHttpRequest":
        data = {"is_ok": False}
        if request.method == "GET":
            try:
                sample_pk = request.GET.get("sample_pk")
                run_pk = request.GET.get("run_pk")
                reference = request.GET.get("accid")
                unique_id = request.GET.get("unique_id")

                sample = PIProject_Sample.objects.get(pk=int(sample_pk))
                sample_name = sample.name
                run = RunMain.objects.get(pk=int(run_pk))

                ref_map = ReferenceMap_Main.objects.get(
                    reference=unique_id, sample=sample, run=run
                )

                def remove_pre_static(path: str) -> str:
                    cwd = os.getcwd()
                    if path.startswith(cwd):
                        path = path[len(cwd) :]

                    path = path.replace(STATIC_ROOT, STATIC_URL)

                    return path

                #################################################
                ### bam file
                path_name_bam = remove_pre_static(
                    ref_map.bam_file_path,
                )
                path_name_bai = remove_pre_static(
                    ref_map.bai_file_path,
                )
                path_name_reference = remove_pre_static(
                    ref_map.fasta_file_path,
                )
                path_name_reference_index = remove_pre_static(
                    ref_map.fai_file_path,
                )
                path_name_vcf = remove_pre_static(ref_map.vcf)

                data["is_ok"] = True
                data["path_bam"] = mark_safe(request.build_absolute_uri(path_name_bam))

                data["path_reference"] = mark_safe(
                    request.build_absolute_uri(path_name_reference)
                )
                data["path_reference_index"] = mark_safe(
                    request.build_absolute_uri(path_name_reference_index)
                )
                data["reference_name"] = reference

                #### other files
                data["bam_file_id"] = mark_safe(
                    '<strong>Bam file:</strong> <a href="{}" download="{}"> {}</a>'.format(
                        path_name_bam,
                        os.path.basename(path_name_bam),
                        os.path.basename(path_name_bam),
                    )
                )
                data["bai_file_id"] = mark_safe(
                    '<strong>Bai file:</strong> <a href="{}" download="{}"> {}</a>'.format(
                        path_name_bai,
                        os.path.basename(path_name_bai),
                        os.path.basename(path_name_bai),
                    )
                )
                data["vcf_file_id"] = mark_safe(
                    '<strong>Vcf file:</strong> <a href="{}" download="{}"> {}</a>'.format(
                        path_name_vcf,
                        os.path.basename(path_name_vcf),
                        os.path.basename(path_name_vcf),
                    )
                )
                data["reference_id"] = mark_safe(
                    '<strong>Reference:</strong> <a href="{}" download="{}"> {}</a>'.format(
                        path_name_reference,
                        os.path.basename(path_name_reference),
                        os.path.basename(path_name_reference),
                    )
                )
                data["reference_index_id"] = mark_safe(
                    '<strong>Ref. index:</strong> <a href="{}" download="{}"> {}</a>'.format(
                        path_name_reference_index,
                        os.path.basename(path_name_reference_index),
                        os.path.basename(path_name_reference_index),
                    )
                )

                data["static_dir"] = run.static_dir
                data["sample_name"] = sample_name
            except Exception as e:

                data["is_error"] = True
                data["error_message"] = "Error in IGV_display: {}".format(e)

        return JsonResponse(data)
