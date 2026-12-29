import logging, argparse, sys; logging.disable(logging.CRITICAL)
from neoswga.core import parameter
from neoswga.cli._common import load_preset_conditions
def run(preset=None):
    parameter._preset_overlay = load_preset_conditions(preset) if preset else {}

    class A: pass
    a=A(); a.json_file=sys.argv[1]
    for k in ["data_dir","src_dir","min_fg_freq","max_bg_freq","min_tm","max_tm","max_gini","max_primer","min_amp_pred","cpus","max_dimer_bp","max_self_dimer_bp","verbose","drop_iterations","iterations","top_set_count","retries","max_sets","selection_metric","fg_circular","bg_circular","min_k","max_k","fasta_fore","fasta_back","kmer_fore","kmer_back"]:
        setattr(a,k,None)
    parameter.get_params(a)
    print(preset, {k:getattr(parameter,k) for k in ("polymerase","reaction_temp","min_tm","max_tm","min_k","max_k","mg_conc","na_conc","dntp_conc","dtt_mm","primer_conc","betaine_m")})
for p in (None,"bst","klenow","enhanced_equiphi29"):
    try: run(p)
    except Exception as e: print(p,"ERR",type(e).__name__,e)
