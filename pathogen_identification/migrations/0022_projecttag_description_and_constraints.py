from django.db import migrations, models
from django.db.models import Count, Min


def dedupe_project_tags(apps, schema_editor):
    ProjectTag = apps.get_model("pathogen_identification", "ProjectTag")
    ProjectTagAssignment = apps.get_model(
        "pathogen_identification", "ProjectTagAssignment"
    )

    duplicate_tags = list(
        ProjectTag.objects.filter(is_deleted=False, owner_id__isnull=False)
        .values("owner_id", "name")
        .annotate(n=Count("id"), keep_id=Min("id"))
        .filter(n__gt=1)
    )

    for duplicate in duplicate_tags:
        tags = list(
            ProjectTag.objects.filter(
                owner_id=duplicate["owner_id"],
                name=duplicate["name"],
                is_deleted=False,
            ).order_by("id")
        )
        keep_tag = tags[0]

        for duplicate_tag in tags[1:]:
            for assignment in ProjectTagAssignment.objects.filter(
                tag=duplicate_tag
            ):
                if ProjectTagAssignment.objects.filter(
                    tag=keep_tag, project_id=assignment.project_id
                ).exists():
                    assignment.delete()
                else:
                    ProjectTagAssignment.objects.filter(pk=assignment.pk).update(
                        tag_id=keep_tag.id
                    )

            duplicate_tag.is_deleted = True
            duplicate_tag.save(update_fields=["is_deleted"])

    duplicate_assignments = list(
        ProjectTagAssignment.objects.values("tag_id", "project_id")
        .annotate(n=Count("id"), keep_id=Min("id"))
        .filter(n__gt=1)
    )

    for duplicate in duplicate_assignments:
        extra_ids = list(
            ProjectTagAssignment.objects.filter(
                tag_id=duplicate["tag_id"],
                project_id=duplicate["project_id"],
            )
            .order_by("id")
            .values_list("id", flat=True)
        )[1:]
        ProjectTagAssignment.objects.filter(id__in=extra_ids).delete()


class Migration(migrations.Migration):

    dependencies = [
        ("pathogen_identification", "0021_runreadsregister_depleted_excluded_reads_r1_and_more"),
    ]

    operations = [
        migrations.AddField(
            model_name="projecttag",
            name="description",
            field=models.CharField(blank=True, default="", max_length=300),
        ),
        migrations.RunPython(dedupe_project_tags, migrations.RunPython.noop),
        migrations.AddConstraint(
            model_name="projecttag",
            constraint=models.UniqueConstraint(
                condition=models.Q(is_deleted=False),
                fields=("owner", "name"),
                name="unique_active_projecttag_owner_name",
            ),
        ),
        migrations.AddConstraint(
            model_name="projecttagassignment",
            constraint=models.UniqueConstraint(
                fields=("tag", "project"),
                name="unique_projecttagassignment_tag_project",
            ),
        ),
    ]
