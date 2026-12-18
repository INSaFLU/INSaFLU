from django.db import migrations, models


class Migration(migrations.Migration):

    dependencies = [
        ('pathogen_identification', '0016_alter_runmain_assembly_performed'),
    ]

    operations = [
        migrations.AddField(
            model_name='referencesourcefile',
            name='accession_version',
            field=models.CharField(blank=True, max_length=100, null=True),
        ),
        migrations.AddField(
            model_name='referencesourcefile',
            name='accession_fingerprint',
            field=models.CharField(blank=True, max_length=64, null=True),
        ),
        migrations.AddField(
            model_name='referencesourcefile',
            name='accession_state',
            field=models.CharField(blank=True, max_length=32, null=True),
        ),
        migrations.AddField(
            model_name='referencesourcefile',
            name='accession_source_url',
            field=models.TextField(blank=True, null=True),
        ),
        migrations.AddField(
            model_name='referencesourcefile',
            name='accession_updated_at',
            field=models.DateTimeField(blank=True, null=True),
        ),
    ]
