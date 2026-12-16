import sys
sys.path.append("/opt/src")
sys.path.append("/opt/src/pmo_scripts")
from transformer import transform_panel_info, transform_mhap_info
import json
import pandas as pd

wrangler_table=snakemake.input.final_table
mip_arms=snakemake.input.mip_arms
gff_URL=snakemake.params.gff_URL
genome_name=snakemake.params.genome_name
taxon_ID=snakemake.params.species_ID
genome_URL=snakemake.params.genome_URL
panel_ID=snakemake.params.panel_ID
version=snakemake.params.genome_version
bioinfo_ID=snakemake.params.wrangled_name
selected_additional_fields=None

def make_panel_pmo():
	'''
	creates a json formatted PMO from the MIP arms file (the panel of MIPs from
	the project resources folder)
	'''
	genome_info={"name": genome_name,
			"taxon_id": taxon_ID,
			"url": genome_URL,
			"version": version}
	field_mapping={'target_id': 'mip_id', 'forward_primers': 'extension_arm', 'reverse_primers': 'ligation_arm'}
	df=pd.read_csv(mip_arms, sep='\t')
	return transform_panel_info(df, panel_ID, field_mapping, genome_info,
										selected_additional_fields)

def make_microhaplotype_pmo():
	'''
	creates a json formatted PMO from the allInfo file (the wrangled output of
	miptools wrangler).
	'''
	field_mapping={'sampleID': 's_Sample', 'locus': 'p_targetName', 'asv': 'c_seq', 'reads': 'c_barcodeCnt'}
	df=pd.read_csv(wrangler_table, sep='\t')
	return transform_mhap_info(
	df, bioinfo_ID, field_mapping, selected_additional_fields)

panel_pmo=make_panel_pmo()
microhaplotype_pmo=make_microhaplotype_pmo()

with open(snakemake.output.panel_pmo, 'w') as panel_file:
	panel_file.write(panel_pmo)
with open(snakemake.output.microhaplotype_pmo, 'w') as microhaplotype_file:
	microhaplotype_file.write(microhaplotype_pmo)

# the combined PMO is a single JSON object holding the panel and microhaplotype
# sections (previously the two JSON strings were concatenated, which is not
# valid JSON)
combined={**json.loads(panel_pmo), **json.loads(microhaplotype_pmo)}
with open(snakemake.output.combined_pmo, 'w') as combined_file:
	json.dump(combined, combined_file, indent=4)
