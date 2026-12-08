import gzip
import hashlib
import shutil
from pathlib import Path
from aos.logger import setup_logger
import requests
import click
from importlib.metadata import version

ENCODE_URL = 'https://www.encodeproject.org'
# mm10 references of the ENCODE ATAC-seq pipeline the BAMs were made with: (url, md5 of the .gz).
ENCODE_REFERENCE = {
    'encode_genome.fa.gz': (
        f'{ENCODE_URL}/files/mm10_no_alt_analysis_set_ENCODE/@@download/mm10_no_alt_analysis_set_ENCODE.fasta.gz',
        'c3eba224e059be03bdf1de2f30c1a969',
    ),
    'encode_genes.gtf.gz': (
        f'{ENCODE_URL}/files/gencode.vM21.primary_assembly.annotation_UCSC_names/@@download/gencode.vM21.primary_assembly.annotation_UCSC_names.gtf.gz',
        'f33917459610ce3c29066a1619bd2160',
    ),
    'encode_rar.bed.gz': (
        f'{ENCODE_URL}/files/ENCFF547MET/@@download/ENCFF547MET.bed.gz',
        '5d19eeb4197ae10540252c61399f3131',
    ),
}
# The ENCODE blacklist has no chrM, AOS expects the mitochondrial genome in the rar file.
MM10_CHRM = 'chrM\t0\t16299\n'
# Embryonic day per stage, birth (P0) taken as E19.5.
ENCODE_DAYS = {'E11.5': 11.5, 'E12.5': 12.5, 'E13.5': 13.5, 'E14.5': 14.5, 'E15.5': 15.5, 'E16.5': 16.5, 'P0': 19.5}
ENCODE_COMPARISON = """day_continuous:
  type: timecourse
  time: 'day'
  time_type: 'continuous'
  interaction: 'tissue'

day_ordinal:
  type: timecourse
  time: 'day'
  time_type: 'ordinal'
  order:
""" + "".join(f"    - '{day}'\n" for day in ENCODE_DAYS.values()) + """  interaction: 'tissue'

tissue:
  type: reduced
  reduced: '~day'

forebrain_E11.5_vs_P0:
  type: twogroup
  design: ~tissue*day
  E11.5:
    tissue: 'forebrain'
    day: 11.5
  P0:
    tissue: 'forebrain'
    day: 19.5
"""


def _md5(path):
    md5_hash = hashlib.md5()
    with open(path, 'rb') as f:
        for byte_block in iter(lambda: f.read(1024 * 1024), b""):
            md5_hash.update(byte_block)
    return md5_hash.hexdigest()


@click.command(
        context_settings=dict(
            help_option_names=["-h", "--help"]
            )
    )
@click.option(
    '-o',
    '--outputdir',
    default='aos_example',
    help='Specify a directory to download the example data to.'
)
@click.argument(
    'dataset',
    default='all',
    type=click.Choice(['all', 'immgen', 'cele', 'encode'], case_sensitive=False),
)
def download_example(dataset: str, outputdir: str):
    AOSExample(outputdir, dataset)


class AOSExample:
    '''
    Download example data for AOS.
    '''

    def __init__(self, output: str, dataset: str) -> None:
        self.output = Path(output)
        self.output.mkdir(parents=True, exist_ok=True)
        self.dataset = dataset
        self.base_url = 'https://zenodo.org/record/19296250/files/'
        self.wanted_files = {
            'cele': {
                "Auxin_22h_rep1.cram": "3a21fa9c12f3cf995bd3c93ad4cc406c",
                "Auxin_22h_rep2.cram": "4e40293b6f7769cfe0f2f8906bd0d71b",
                "Auxin_23h_rep1.cram": "64416558b15fae7bbf85d1b3158e16bc",
                "Auxin_23h_rep2.cram": "13a0f89606c63e4d2c1bbdb4a0dc5ed0",
                "Auxin_24h_rep1.cram": "13679f1988e9e827b632b320c9bdfecb",
                "Auxin_24h_rep2.cram": "6eedcd2bdb500d7e261566cfc5cd247f",
                "Auxin_25h_rep1.cram": "321a7a5ecdf250be03efe7ae56a1c47f",
                "Auxin_25h_rep2.cram": "3afcd6c4e068e26e34ba0f024f5dbde6",
                "Auxin_26h_rep1.cram": "bfdc88678463d3a0d53df17fa74bfafb",
                "Auxin_26h_rep2.cram": "bf9c05bcf67db7632b0ed0cb1a2aaf89",
                "Auxin_27h_rep1.cram": "3668663d3d483198e091ebf47f41ba6a",
                "Auxin_27h_rep2.cram": "7623b876583cb2560a95b00342bfd1e4",
                "Auxin_28h_rep1.cram": "bf6d8401f111c49521a86d45269dc990",
                "Auxin_28h_rep2.cram": "6ba00cedb88143c8a056415cdfd82926",
                "Auxin_29h_rep1.cram": "61a3d0fb2d9b14c3f542069a9b3f1b19",
                "Auxin_29h_rep2.cram": "9e5d18cb32c6484c332355031adec043",
                "Auxin_30h_rep1.cram": "a5e0184cc19591f7579ff17ead83a027",
                "Auxin_30h_rep2.cram": "9c1d54fca0eae86a183c33c0962557f9",
                "Auxin_31h_rep1.cram": "30fc30607c5d12098dea337e192cd7ea",
                "Auxin_31h_rep2.cram": "4c1cdd0c867cbd8be0472f14dfad5c46",
                "cele_accessions.txt": "af38580ec72cfff531d276613dad08a5",
                "cele_comparison.yaml": "8830b8bdc15fc364b4d82e41b582ad9a",
                "cele_genes.gtf": "38579d77ef01a295b7009dfcfdc2c32b",
                "cele_genome.fa": "d570defcdc006a7c2859fc92dbb21bc4",
                "cele_genome.fa.fai": "024293aa8ce44cdaa5651fcf3d7492a5",
                "cele_rar.bed": "e256fbb048afb2ce1398a46cc50b9e46",
                "cele_samplesheet.tsv": "a2504774c0b996b8f885efca1824aceb",
                "EtOH_22h_rep1.cram": "8adad133373aea86293cd7053074e4c3",
                "EtOH_22h_rep2.cram": "79b769eaeeb4698d218936f15fbd5fd8",
                "EtOH_23h_rep1.cram": "fea3492214d1985e57d7df6ea48b2f13",
                "EtOH_23h_rep2.cram": "3af1f10b0a5c1ff098454587e7939903",
                "EtOH_24h_rep1.cram": "c9cb3ddabefead7db57199781e57a490",
                "EtOH_24h_rep2.cram": "bc86a2ec804f45fa8282b0d8d48b752a",
                "EtOH_25h_rep1.cram": "af2eb56f6291663da031bc2de9869667",
                "EtOH_25h_rep2.cram": "27fef1210576a91c8a2bb790afefb251",
                "EtOH_26h_rep1.cram": "68b1a2238e51188d28068cc0bce91649",
                "EtOH_26h_rep2.cram": "c30333b6e1426f888f496a0b4c298abb",
                "EtOH_27h_rep1.cram": "231d7df24436cb1fc5a4efb30007963c",
                "EtOH_27h_rep2.cram": "2a5cafd47a1928d5ad08f9bb35c9eb98",
                "EtOH_28h_rep1.cram": "bbb35b8682d80efe3c2bab934d843205",
                "EtOH_28h_rep2.cram": "8ead8d3543acacca7516af4a8897176e",
                "EtOH_29h_rep1.cram": "d953c5148b74019e92f91b4f84a80b3f",
                "EtOH_29h_rep2.cram": "f68fd6da0f241446117460623432e85f",
                "EtOH_30h_rep1.cram": "6959a75f03f85e059e5584f7ee430a5e",
                "EtOH_30h_rep2.cram": "1d48e3682df73bafb7038262867c3ea0",
                "EtOH_31h_rep1.cram": "9578175c0a4d9bea6cfce73d8263bab5",
                "EtOH_31h_rep2.cram": "4b1877597b2fe4cc73f6626a96417448",
                "jaspar_meme.txt": "f13586919bbc809524a7a4ac0f815aed",
            },
            'immgen': {
                'immgen_accessions.txt': '64bd99e8fb4098041d8068319b1671ef',
                'immgen_genes.gtf': '1b63667effee9e06b46a189a126bc5f6',
                'immgen_genome.fa': '32cfe205a8fc667094334f74085dac80',
                'immgen_genome.fa.fai': 'e975a9f9949b3de65167b1bd82352952',
                'immgen_rar.bed': '0cd3de126237f3d6d9da9ef023caadf7',
                "preT_DN1_Th_rep1.cram": "8d833cbfb37351e74f9a69566436f245",
                "preT_DN1_Th_rep2.cram": "364a2e0b5ba629cd233b666bcf0fe084",
                "preT_DN2b_Th_rep1.cram": "d8db733101847b4dda7c142cd18c7eae",
                "preT_DN2b_Th_rep2.cram": "022aefa27a8ecf71f3663e86bc50c5b9",
                "preT_DN3_Th_rep1.cram": "38cbacb48a79b6dab9d67f382276e5b5",
                "preT_DN3_Th_rep2.cram": "0f0fe0043cb08d777bf9e99f129967fd",
                "T_4_Th_rep1.cram": "205a0731dc549554bfe3dcbd846e88b5",
                "T_4_Th_rep2.cram": "f00aefbda0b0839ad21e6eebd8b5b538",
                "T_8_Th_rep1.cram": "eed0f8f9e42c5bae95e26044a9a9d852",
                "T_8_Th_rep2.cram": "837003be71dd5614b5db899b7d039123",
                "T_DP_Th_rep1.cram": "537d90b9d86158501eeb8daffa8a511a",
                "T_DP_Th_rep2.cram": "194cc34b62b68e49f6842de6941f950c",
                "jaspar_meme.txt": "f13586919bbc809524a7a4ac0f815aed",
                "immgen_samplesheet.tsv": "17f5e650a08c20e21657b7b1f470660c",
                "immgen_comparison.yaml": "77f7c1daad8def454ffb04e88867a707",
            },
            # encode: (experiment, file accession, md5) of the filtered BAMs (default analysis, mm10).
            'encode': {
                "embryonicfacialprominence_E11.5_rep1.bam": ("ENCSR150RMQ", "ENCFF248ZNN", "d0d4062def9caa82dbab3e05cf5c687f"),
                "embryonicfacialprominence_E11.5_rep2.bam": ("ENCSR150RMQ", "ENCFF346BEW", "c0fec5d91813b5037d1e056304780612"),
                "embryonicfacialprominence_E12.5_rep1.bam": ("ENCSR031HDN", "ENCFF984ZYD", "8a0aa45437cc72c73544092b07f3b8ca"),
                "embryonicfacialprominence_E12.5_rep2.bam": ("ENCSR031HDN", "ENCFF228HHT", "31fa062b7029273fc221d70a051747bd"),
                "embryonicfacialprominence_E13.5_rep1.bam": ("ENCSR358MOW", "ENCFF821VMV", "8b48fb01e8d3526372df25e9b25d8a1b"),
                "embryonicfacialprominence_E13.5_rep2.bam": ("ENCSR358MOW", "ENCFF290VCT", "34e5dd875cd26dd6f08984aa0692da1c"),
                "embryonicfacialprominence_E14.5_rep1.bam": ("ENCSR876SYO", "ENCFF321XSE", "b7027a7349fda99d0ecd375e4edc5fdd"),
                "embryonicfacialprominence_E14.5_rep2.bam": ("ENCSR876SYO", "ENCFF072SUR", "ac8d1bbd20e2ac6c93958e44ea043d09"),
                "embryonicfacialprominence_E15.5_rep1.bam": ("ENCSR261ICG", "ENCFF193XCQ", "a51fc519ecefb0fc92f0032b18e0359d"),
                "embryonicfacialprominence_E15.5_rep2.bam": ("ENCSR261ICG", "ENCFF180TCT", "1117d97b7e34a049f3d3e618cc805af1"),
                "forebrain_E11.5_rep1.bam": ("ENCSR273UFV", "ENCFF317LET", "be5ad03ed8884da041bd8f0147f94296"),
                "forebrain_E11.5_rep2.bam": ("ENCSR273UFV", "ENCFF765GMR", "41056f3edc345e4ff4f3e59cc8ebadee"),
                "forebrain_E12.5_rep1.bam": ("ENCSR559FAJ", "ENCFF688HAO", "d7fd2351ff8959b4ed623d78a3d4e4b5"),
                "forebrain_E12.5_rep2.bam": ("ENCSR559FAJ", "ENCFF863YVC", "404ad5396bd7b631e461ac5e3b9defac"),
                "forebrain_E13.5_rep1.bam": ("ENCSR903GMO", "ENCFF551HRO", "6fbdd7addf8d75ff67c0c498340daee6"),
                "forebrain_E13.5_rep2.bam": ("ENCSR903GMO", "ENCFF698XGG", "57119c1a747cca668d80e3cfbbb63c0d"),
                "forebrain_E14.5_rep1.bam": ("ENCSR810HQR", "ENCFF030WVI", "15a9a179f3f3345c8754fa5a5f660df2"),
                "forebrain_E14.5_rep2.bam": ("ENCSR810HQR", "ENCFF469UKA", "93ef55b280541322ba47c7bdf3a99016"),
                "forebrain_E15.5_rep1.bam": ("ENCSR976LWP", "ENCFF698WXE", "fe9f5e6907f9f32690e874cb00bedf14"),
                "forebrain_E15.5_rep2.bam": ("ENCSR976LWP", "ENCFF238LFO", "3c98695b9740fccec2b96634e777f2d1"),
                "forebrain_E16.5_rep1.bam": ("ENCSR836PUC", "ENCFF410SFZ", "0f8d16b266d1a97a0c133a7f7e953ba7"),
                "forebrain_E16.5_rep2.bam": ("ENCSR836PUC", "ENCFF636LET", "10de2543c317918a257aed0ad495d54c"),
                "forebrain_P0_rep1.bam": ("ENCSR310MLB", "ENCFF879DTA", "049e7693def51c33aa010926217475b7"),
                "forebrain_P0_rep2.bam": ("ENCSR310MLB", "ENCFF674PHF", "bc2bbe2fa37bb34dd5bf5126c4492476"),
                "heart_E11.5_rep1.bam": ("ENCSR820ACB", "ENCFF108LKO", "feca2de81d0cb9beb455c3468c056e4d"),
                "heart_E11.5_rep2.bam": ("ENCSR820ACB", "ENCFF488ZAF", "d68e59575dbb246d45a09d4c6bf21002"),
                "heart_E12.5_rep1.bam": ("ENCSR652CNN", "ENCFF920ADT", "a27380d666daf7abb14b1878d97e2eb6"),
                "heart_E12.5_rep2.bam": ("ENCSR652CNN", "ENCFF130FMW", "da96308453d7cf0a79734d0c6bb5c1ab"),
                "heart_E13.5_rep1.bam": ("ENCSR552ABC", "ENCFF436FFL", "ea6551ac55979b45188f92f1d8be56dd"),
                "heart_E13.5_rep2.bam": ("ENCSR552ABC", "ENCFF733TQG", "dcfbcf933129b59bdb0354d6d03a7247"),
                "heart_E14.5_rep1.bam": ("ENCSR068YGC", "ENCFF458FPV", "52d3b36bb5ab973b214a1d7ab3758ca5"),
                "heart_E14.5_rep2.bam": ("ENCSR068YGC", "ENCFF212VZR", "2503ff44ea36e4bab7c5a8329c752639"),
                "heart_E15.5_rep1.bam": ("ENCSR603MWL", "ENCFF599YGV", "f3c8a1beb77ead65955543fc55d4f9eb"),
                "heart_E15.5_rep2.bam": ("ENCSR603MWL", "ENCFF693XAU", "bdf7d3c9277836f3712b79a25ff6f9e4"),
                "heart_E16.5_rep1.bam": ("ENCSR371KFW", "ENCFF730EZN", "37eb7edddbf6ec7967222238330c7f8d"),
                "heart_E16.5_rep2.bam": ("ENCSR371KFW", "ENCFF954QZH", "9e1d14180499528fcd5869965436e423"),
                "heart_P0_rep1.bam": ("ENCSR451NAE", "ENCFF439AXB", "beb2a423eb9976fb6f3c7086f9e0bfde"),
                "heart_P0_rep2.bam": ("ENCSR451NAE", "ENCFF277NXD", "7d4e56a5e4a961fd78af8ecbfd84677b"),
                "hindbrain_E11.5_rep1.bam": ("ENCSR012YAB", "ENCFF987NBY", "f6bac9157d990e468ccbd9cb298c883e"),
                "hindbrain_E11.5_rep2.bam": ("ENCSR012YAB", "ENCFF404WLO", "bce3df40461bfae148326e586b563082"),
                "hindbrain_E12.5_rep1.bam": ("ENCSR088UYE", "ENCFF808YER", "9115863a33de9911fbc85f0ba2e395a7"),
                "hindbrain_E12.5_rep2.bam": ("ENCSR088UYE", "ENCFF818BLJ", "c0f2b664fb8fed2f1496718451a3f0e9"),
                "hindbrain_E13.5_rep1.bam": ("ENCSR176BYZ", "ENCFF231TFZ", "0d4ce190e1bd1a736141f8d249b4a717"),
                "hindbrain_E13.5_rep2.bam": ("ENCSR176BYZ", "ENCFF978ZPR", "c6dae0de4fcf14ff6f76409132a9833d"),
                "hindbrain_E14.5_rep1.bam": ("ENCSR798FDL", "ENCFF376CJA", "50b7aa62c8cb979f74068373c451fb6d"),
                "hindbrain_E14.5_rep2.bam": ("ENCSR798FDL", "ENCFF833UEA", "a78a383b75a635b21933884937dc732f"),
                "hindbrain_E15.5_rep1.bam": ("ENCSR662KNY", "ENCFF856IJX", "6b503b4a9a17ae32bf3a65f7f6c54457"),
                "hindbrain_E15.5_rep2.bam": ("ENCSR662KNY", "ENCFF018UBX", "53f0fbdb0bcd132331298f5769a6f573"),
                "hindbrain_E16.5_rep1.bam": ("ENCSR623GSD", "ENCFF685HOJ", "93b457eca8a7ec719eac10b87a779b6d"),
                "hindbrain_E16.5_rep2.bam": ("ENCSR623GSD", "ENCFF111WHF", "e8c29d14c825e572644dea3d2ceb72db"),
                "hindbrain_P0_rep1.bam": ("ENCSR312LQX", "ENCFF180ZOM", "f1f5b5b4a52a766899266cf23c3deb3c"),
                "hindbrain_P0_rep2.bam": ("ENCSR312LQX", "ENCFF533FUU", "ee17206e3778c4eca1958cbcc91e1d3c"),
                "intestine_E14.5_rep1.bam": ("ENCSR150EOO", "ENCFF068RDK", "6a66bc89fad76d0386f19b4d5ec9e14b"),
                "intestine_E14.5_rep2.bam": ("ENCSR150EOO", "ENCFF836CCK", "d8a770234571245f9ac5863a5d3a0563"),
                "intestine_E15.5_rep1.bam": ("ENCSR961SMM", "ENCFF024CZD", "a5681ed182d53fb40f08d3bb8518b1ae"),
                "intestine_E15.5_rep2.bam": ("ENCSR961SMM", "ENCFF491XXN", "3d6230c7252992849367146261f22c34"),
                "intestine_E16.5_rep1.bam": ("ENCSR966ORC", "ENCFF083AFW", "d2a47c78f00f0d4362da43c49f4855a9"),
                "intestine_E16.5_rep2.bam": ("ENCSR966ORC", "ENCFF628QWO", "7eb138863aca5ff145afa8caea9f7393"),
                "intestine_P0_rep1.bam": ("ENCSR079GOY", "ENCFF714QEC", "807cb441beda5d62dcd4f2dcdce64c7d"),
                "intestine_P0_rep2.bam": ("ENCSR079GOY", "ENCFF932QCX", "694c9212e660f6da9ea5e116a43e0ef7"),
                "kidney_E14.5_rep1.bam": ("ENCSR758IRM", "ENCFF389HVM", "98f567c1f118dbe0253f3c80d549de68"),
                "kidney_E14.5_rep2.bam": ("ENCSR758IRM", "ENCFF690HYA", "0e2222b6754962b76cd8182865405a20"),
                "kidney_E15.5_rep1.bam": ("ENCSR023QZX", "ENCFF861CHD", "2e88cc4059774e17b61396afd2fb5642"),
                "kidney_E15.5_rep2.bam": ("ENCSR023QZX", "ENCFF284RVJ", "950eec5c20bc94cd3c0a7ccbce32817d"),
                "kidney_E16.5_rep1.bam": ("ENCSR732OTZ", "ENCFF018UEW", "7808e3d41d77d8421b5475d861e1d308"),
                "kidney_E16.5_rep2.bam": ("ENCSR732OTZ", "ENCFF146CZD", "bcc9ba53586c7a12b90effe64e94d6d6"),
                "kidney_P0_rep1.bam": ("ENCSR389CLN", "ENCFF163CIG", "07f5fec1702d4901a5c5f8a73084ef60"),
                "kidney_P0_rep2.bam": ("ENCSR389CLN", "ENCFF310SJV", "2406ea7f088d9ce30c0b80bc09a674d7"),
                "limb_E11.5_rep1.bam": ("ENCSR377YDY", "ENCFF337KGL", "cf28cbd19eb4ace782f743478c9866fa"),
                "limb_E11.5_rep2.bam": ("ENCSR377YDY", "ENCFF307BQB", "015c175b77be84355b226d0ada9de7cd"),
                "limb_E12.5_rep1.bam": ("ENCSR551WBK", "ENCFF549HWW", "6d2baaf08dfe2ed789774e1b384ada7e"),
                "limb_E12.5_rep2.bam": ("ENCSR551WBK", "ENCFF643FSQ", "e973abd6ce9b1fefe69b60bfbfc8abd1"),
                "limb_E13.5_rep1.bam": ("ENCSR896XIN", "ENCFF769HYS", "e2ffa8680e0de8d7b18f8a134ce8aae0"),
                "limb_E13.5_rep2.bam": ("ENCSR896XIN", "ENCFF814JUH", "4c2e34dd1c3d91098738792f07e29e8b"),
                "limb_E14.5_rep1.bam": ("ENCSR460BUL", "ENCFF949KDH", "4794557c9c017c9d638030188f1b4af1"),
                "limb_E14.5_rep2.bam": ("ENCSR460BUL", "ENCFF941YHQ", "b5d76a84d5c25ed9a69fa6e8ffbc9af0"),
                "limb_E15.5_rep1.bam": ("ENCSR204ZTY", "ENCFF757HRQ", "3afdcb9553842bf19641f30d19e2820d"),
                "limb_E15.5_rep2.bam": ("ENCSR204ZTY", "ENCFF319HKD", "f65a7c526da77e4f928aa9e5c8a68696"),
                "liver_E11.5_rep1.bam": ("ENCSR785NEL", "ENCFF055IQW", "0d2ed4743db242075e99da277f610e6c"),
                "liver_E11.5_rep2.bam": ("ENCSR785NEL", "ENCFF573TTZ", "a693385990fe51371552bd23260951a2"),
                "liver_E12.5_rep1.bam": ("ENCSR302LIV", "ENCFF670GZL", "b6510566b3e32da5a302da0ea081e502"),
                "liver_E12.5_rep2.bam": ("ENCSR302LIV", "ENCFF711WTW", "5aad0f89008b55898289418c9cb17208"),
                "liver_E13.5_rep1.bam": ("ENCSR343TXK", "ENCFF982RWB", "dab3ffa07a0389a50a50f2717943e91f"),
                "liver_E13.5_rep2.bam": ("ENCSR343TXK", "ENCFF471NMN", "2657ffe1818125b0123c98c257068fcb"),
                "liver_E14.5_rep1.bam": ("ENCSR032HKE", "ENCFF146AZT", "59da1f0a8809732cfc94d57425a3e2f8"),
                "liver_E14.5_rep2.bam": ("ENCSR032HKE", "ENCFF128LGT", "29621f235485199f6991f0a4268c9d61"),
                "liver_E15.5_rep1.bam": ("ENCSR465PYP", "ENCFF565NOC", "2db5869d9ae3f33850150cff942c39be"),
                "liver_E15.5_rep2.bam": ("ENCSR465PYP", "ENCFF143IYU", "f2e7ca622e0ac7b786015143f204bab8"),
                "liver_E16.5_rep1.bam": ("ENCSR255XTC", "ENCFF458BLU", "752543edddd5a9ce30afe7f94172af39"),
                "liver_E16.5_rep2.bam": ("ENCSR255XTC", "ENCFF850ETL", "3f900e742faacdc39caa4469454f8d3a"),
                "liver_P0_rep1.bam": ("ENCSR609OHJ", "ENCFF739UEM", "a8afa584a2cf79938ebb31b12cba7cd3"),
                "liver_P0_rep2.bam": ("ENCSR609OHJ", "ENCFF278TGB", "3c25ead692bc8fc4f54646d76a162305"),
                "lung_E14.5_rep1.bam": ("ENCSR335VJW", "ENCFF155RBY", "d466cb8211e07a64c9503bc197b1bc02"),
                "lung_E14.5_rep2.bam": ("ENCSR335VJW", "ENCFF045XJN", "55a0a8721a8b092f4877656452804d20"),
                "lung_E15.5_rep1.bam": ("ENCSR668EIA", "ENCFF264STA", "af334a22fd52311f996c461c24fca93c"),
                "lung_E15.5_rep2.bam": ("ENCSR668EIA", "ENCFF314TFO", "1d1b77803232fc30124848325968e68e"),
                "lung_E16.5_rep1.bam": ("ENCSR627OCR", "ENCFF262KZO", "a8c16e1f9cc70e6f13741948fe93512c"),
                "lung_E16.5_rep2.bam": ("ENCSR627OCR", "ENCFF777XWC", "37df4bd86a7c3d0799c5c7cf9d3d69db"),
                "lung_P0_rep1.bam": ("ENCSR102NGD", "ENCFF751ZFC", "f1b75e992c62e27d538067075c9027a4"),
                "lung_P0_rep2.bam": ("ENCSR102NGD", "ENCFF997WOW", "958ef5690739c5cac60237dd1a70d059"),
                "midbrain_E11.5_rep1.bam": ("ENCSR382RUC", "ENCFF876OCM", "db87a3f28c3073fcb2fcd1cc3fdaddca"),
                "midbrain_E11.5_rep2.bam": ("ENCSR382RUC", "ENCFF101USP", "f084c3a2fd3871a2659cde999a7110c2"),
                "midbrain_E12.5_rep1.bam": ("ENCSR154BXN", "ENCFF522KSO", "a1c1f669d29dd9e78f060f067e86146b"),
                "midbrain_E12.5_rep2.bam": ("ENCSR154BXN", "ENCFF287COZ", "dfe0d655d65980c4191826980e9299bb"),
                "midbrain_E13.5_rep1.bam": ("ENCSR819QOJ", "ENCFF650COT", "c0e89c99b5fe6ad5f55f0cabdbd9a527"),
                "midbrain_E13.5_rep2.bam": ("ENCSR819QOJ", "ENCFF376JYI", "2ba35a090beb5b7f12cbf3cc9b26bb04"),
                "midbrain_E14.5_rep1.bam": ("ENCSR384JBF", "ENCFF953OOJ", "9cc741f107779a8dbbd1d216febfab68"),
                "midbrain_E14.5_rep2.bam": ("ENCSR384JBF", "ENCFF409APA", "2e2f62fed8c908a8601a59ac11b0ebd8"),
                "midbrain_E15.5_rep1.bam": ("ENCSR468GUI", "ENCFF174FGL", "26e97bc53e4cd23ef97fc6ef198743bf"),
                "midbrain_E15.5_rep2.bam": ("ENCSR468GUI", "ENCFF723ENU", "c3900c2693b48e765c3b75431e09f1d8"),
                "midbrain_E16.5_rep1.bam": ("ENCSR096JCC", "ENCFF165IOD", "97623622f725376a8a4c23ba8ed60bac"),
                "midbrain_E16.5_rep2.bam": ("ENCSR096JCC", "ENCFF355SAB", "ca646ce773aab0608faa855e28203db9"),
                "midbrain_P0_rep1.bam": ("ENCSR211OCS", "ENCFF174QXY", "c7404948a45cba361205b363571a51d7"),
                "midbrain_P0_rep2.bam": ("ENCSR211OCS", "ENCFF341HVN", "7e481310233179f316d387833dd28f5c"),
                "neuraltube_E11.5_rep1.bam": ("ENCSR282YTE", "ENCFF267GKR", "defc81b385988d450cec7581c306e371"),
                "neuraltube_E11.5_rep2.bam": ("ENCSR282YTE", "ENCFF742RLX", "47ccc631afb0ec3b60c2b799f6655ab7"),
                "neuraltube_E12.5_rep1.bam": ("ENCSR690VOH", "ENCFF075FXH", "a10d2ceac2e25d37525e368d3ea651fb"),
                "neuraltube_E12.5_rep2.bam": ("ENCSR690VOH", "ENCFF806QOB", "22836c68ce83231b53553c0df6c0b9cf"),
                "neuraltube_E13.5_rep1.bam": ("ENCSR217NOA", "ENCFF220YHR", "4e5f634da498d5709786899facb38431"),
                "neuraltube_E13.5_rep2.bam": ("ENCSR217NOA", "ENCFF543CWF", "46cc47b8808f061b68f09fc42907ba98"),
                "neuraltube_E14.5_rep1.bam": ("ENCSR700QBR", "ENCFF519OFH", "8ebf9c21c4a06ab93c0cc714855c778c"),
                "neuraltube_E14.5_rep2.bam": ("ENCSR700QBR", "ENCFF890LAA", "a40ed747bf539de5975c433f02c90418"),
                "neuraltube_E15.5_rep1.bam": ("ENCSR983JWA", "ENCFF704IQC", "3ccfe53d2ce64d7f85d75cf6a9b590ee"),
                "neuraltube_E15.5_rep2.bam": ("ENCSR983JWA", "ENCFF518WSC", "07f0e719f33a251a481a9f92078050b4"),
                "stomach_E14.5_rep1.bam": ("ENCSR618HDK", "ENCFF432UIG", "0517749fe6def4fd74fc890641e3f853"),
                "stomach_E14.5_rep2.bam": ("ENCSR618HDK", "ENCFF135HAX", "373877c3ef04e4df14ee37ec306d4031"),
                "stomach_E15.5_rep1.bam": ("ENCSR486XAS", "ENCFF689VXG", "91cb71637d6fa4b11cc0e97c16b552cb"),
                "stomach_E15.5_rep2.bam": ("ENCSR486XAS", "ENCFF691YSL", "51fdc8d9d5ab89719299b87e4cbd5505"),
                "stomach_E16.5_rep1.bam": ("ENCSR363SKQ", "ENCFF172FNI", "15917c500aa292b8125ef8011f2526f7"),
                "stomach_E16.5_rep2.bam": ("ENCSR363SKQ", "ENCFF698XOW", "3d8605e050b21ed22ba5c4d78be32ad1"),
                "stomach_P0_rep1.bam": ("ENCSR597BGP", "ENCFF663ZMH", "5acefdf11667a3b3087fde707ca65d29"),
                "stomach_P0_rep2.bam": ("ENCSR597BGP", "ENCFF969WGB", "b97187870de3829e533a07ca5bbc2a2d"),
            }
        }


        # Set up log
        self.logfile = self.output / 'AOS_example_download.log'
        self.logger = setup_logger(self.logfile)
        self.logger.info(f"AOS - version {version('ATACofthesnake')}")
        self.download_and_verify()


    def download_and_verify(self):
        '''
        Download the actual data.
        '''
        self.logger.info(f"Downloading example data to {self.output.resolve()}")
        match self.dataset:
            case 'all':
                datasets = ['immgen', 'cele', 'encode']
            case 'immgen' | 'cele' | 'encode':
                datasets = [self.dataset]
        wanted = []
        for dataset in datasets:
            Path(self.output / dataset).mkdir(exist_ok=True)
            for fname, entry in self.wanted_files[dataset].items():
                if dataset == 'encode':
                    _, acc, md5 = entry
                    url = f'{ENCODE_URL}/files/{acc}/@@download/{acc}.bam'
                else:
                    md5, url = entry, self.base_url + fname
                wanted.append((dataset, fname, md5, url))
        if 'encode' in datasets:
            # Motifs come from zenodo, shared with immgen and cele.
            jaspar = ('encode', 'jaspar_meme.txt', self.wanted_files['immgen']['jaspar_meme.txt'], self.base_url + 'jaspar_meme.txt')
            wanted = [jaspar] + [('encode', fname, md5, url) for fname, (url, md5) in ENCODE_REFERENCE.items()] + wanted
            self.write_encode_tables()

        verified = 0
        for file in wanted:
            dataset, fname, md5, url = file
            if (self.output / dataset / fname).exists():
                self.logger.info(f"File {fname} already exists, verifying md5. File {verified + 1} of {len(wanted)}")
                if _md5(self.output / dataset / fname) != md5:
                    self.logger.warning(f"MD5 checksum does not match for existing file {fname}, re-downloading.")
                else:
                    self.logger.info(f"MD5 checksum matches for existing file {fname}, skipping download.")
                    verified += 1
                    continue
            self.logger.info(f"Downloading {fname} from {url}...")
            response = requests.get(url, timeout=60, stream=True)
            response.raise_for_status()
            with open(self.output / dataset / fname, 'wb') as f:
                for chunk in response.iter_content(chunk_size=1024 * 1024):
                    f.write(chunk)
            self.logger.info(f"Downloaded {fname}, verifying md5. File {verified + 1} of {len(wanted)}")
            if _md5(self.output / dataset / fname) != md5:
                self.logger.error(f"MD5 checksum does not match for {fname}, Exiting.")
                raise ValueError(f"MD5 checksum does not match for {fname}, something went wrong during download.")
            self.logger.info(f"MD5 checksum matches for {fname}.")
            verified += 1
        if 'encode' in datasets:
            self.prepare_encode_reference()
        self.logger.info(f"All files downloaded and verified successfully under {self.output}")


    def write_encode_tables(self):
        '''
        Samplesheet, comparison and accessions for the ENCODE dataset.
        '''
        encode = self.wanted_files['encode']
        with open(self.output / 'encode' / 'encode_samplesheet.tsv', 'w') as f:
            f.write("sample\ttissue\tday\n")
            for fname in encode:
                sample = fname.removesuffix('.bam')
                tissue, stage, _ = sample.split('_')
                f.write(f"{sample}\t{tissue}\t{ENCODE_DAYS[stage]}\n")
        (self.output / 'encode' / 'encode_comparison.yaml').write_text(ENCODE_COMPARISON)
        with open(self.output / 'encode' / 'encode_accessions.txt', 'w') as f:
            f.write("sample\texperiment\tfile\n")
            for fname, (experiment, acc, _) in encode.items():
                f.write(f"{fname.removesuffix('.bam')}\t{experiment}\t{acc}\n")


    def prepare_encode_reference(self):
        '''
        Decompress the ENCODE references and add chrM to the rar file.
        '''
        for fname in ENCODE_REFERENCE:
            gz = self.output / 'encode' / fname
            out = gz.with_suffix('')
            if out.exists():
                continue
            self.logger.info(f"Decompressing {fname}.")
            part = out.with_name(out.name + '.part')
            if out.name == 'encode_rar.bed':
                with gzip.open(gz, 'rt') as fin, open(part, 'w') as fout:
                    fout.write(fin.read().rstrip('\n') + '\n' + MM10_CHRM)
            else:
                with gzip.open(gz, 'rb') as fin, open(part, 'wb') as fout:
                    shutil.copyfileobj(fin, fout)
            part.rename(out)
