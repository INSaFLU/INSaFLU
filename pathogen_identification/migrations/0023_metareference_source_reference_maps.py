from django.db import migrations, models


class Migration(migrations.Migration):

    dependencies = [
        ("pathogen_identification", "0022_projecttag_description_and_constraints"),
    ]

    operations = [
        migrations.AddField(
            model_name="metareference",
            name="source_reference_maps",
            field=models.ManyToManyField(
                blank=True,
                related_name="meta_references",
                to="pathogen_identification.referencesourcefilemap",
            ),
        ),
    ]
