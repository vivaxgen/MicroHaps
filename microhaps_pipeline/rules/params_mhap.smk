__author__ = 'Hidayat Trimarsanto'

# set variables and configurations
import os
import pathlib
from ngs_pipeline import fileutils


microhaps_basedir = os.environ['MICROHAPS_BASEDIR']

# resetting parameters from ngs-pipeline
deduplicate = False
keep_paired_bam = True
keep_mapped_bam = False
keep_final_bam = True


def get_abspath(p, prefix=microhaps_basedir):
    if p is None:
        return p

    filepath = p.as_posix() if isinstance(p, pathlib.Path) else p
    if (
        filepath.startswith("/")
        or filepath.startswith("./")
        or filepath.startswith("../")
    ):
        return p

    prefix = pathlib.Path(prefix) if isinstance(prefix, str) else prefix
    return (prefix / p).absolute().as_posix()


def is_nextseq_or_novaseq():
    return config['instrument'].lower().startswith('nextseq') or config['instrument'].lower().startswith('novaseq')


targetregion_file = get_abspath(fn if (fn := config.get('targetregion_file')) else None, microhaps_basedir)
insertseq_file = get_abspath(config['insertseq'], microhaps_basedir)
primer_fw_file = get_abspath(config['primer_fw'], microhaps_basedir)
primer_rev_file = get_abspath(config['primer_rev'], microhaps_basedir)
refseq_file = get_abspath(config['refseq_file'], microhaps_basedir)
plate_info_path = config.get("plate_info", None)
plate_info = get_abspath(plate_info_path) if plate_info_path is not None else None 

def all_plates():
    import pandas as pd
    if plate_info is None:
        return ["1"]
    plates = pd.read_table(plate_info)
    return plates["Plate"].unique().tolist()

def all_markers():
    import pandas as pd
    markers = pd.read_table(targetregion_file, header=None, names=["Chr", "Start", "End", "Amplicon_name"])
    return markers["Amplicon_name"].to_list()

Plates = all_plates()
Markers = all_markers()
# define all output files 

outdir = config['outdir']
#in_dir = config['indir']
indir=''

# set read mode

if (manifest_picklefile := config.get('manifest_picklefile', None)):
    import pickle
    with open(manifest_picklefile, 'rb') as fin:
        read_files = pickle.load(fin)
else:
    read_files = fileutils.ReadFileDict(
        config['infiles'],
        underscore=config['underscore'],
        mode=read_mode,
        skip_list=config.get('skip_list', []),
    )
IDs = read_files.keys()


# EOF
