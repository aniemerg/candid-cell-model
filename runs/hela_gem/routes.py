"""Signed paths in Human-GEM v2.2.0, https://doi.org/10.1126/scisignal.aaz1482.

An integer n denotes MARnnnnn, negative for the reverse direction. Each
tuple is a column of an elementary path matrix. Multiplication by the
original S gives exact substrate, product and cofactor coefficients. Only
intermediates internal to a path are assumed to be at steady state.
"""

# Cytosolic availability. All costs here precede aminoacylation. The host
# already charges aminoacylation, elongation and one incorporation per residue.
# LAT1 glutamine exchange in HeLa is supported by Nicklin et al.,
# doi:10.1016/j.cell.2008.11.044. Alternatives are selected from the
# reconstruction, not evidence that each is a large HeLa uptake route.
from .genome_input import INTERFACE

LAT = dict(M=5488, W=5489, F=5490, Y=5491, L=5493, V=5496, I=5499)
# Additional signed alternatives in the reconstruction. Assigning net
# alanine, asparagine or proline exchange to this carrier in HeLa is
# uncertain. Restrict these weaker countersubstrates to a sensitivity.
# Asn exchange in other cancer cells: doi:10.1038/ncomms11457.
# LAT1 vs LAT2 specificity: doi:10.1152/ajpcell.2001.281.4.C1077.
COUNTERS = {
    "A": dict(M=5475, W=5476, F=5477, Y=5478, L=5480, V=5483, I=5486),
    "N": dict(M=5518, W=5528, F=5537, Y=5545, L=5558, V=5568, I=5571),
    "P": dict(M=-5517, W=5527, F=-5536, Y=5544, L=-5557, V=5564, I=-5567),
}
SNAT = dict(A=5305, N=5311, F=5319, G=5320, P=5322, M=5324, T=5326, H=5333, S=6375)
FACILITATED = dict(Y=-5074, W=-5080, F=-5082, L=-5085, V=-5089, I=-5092)
AMINO = {
    **{f"LAT_{k}": (v,) for k, v in LAT.items()},
    **{f"LAT{a}_{k}": (v,) for a, choices in COUNTERS.items() for k, v in choices.items()},
    **{f"SNAT_{k}": (v,) for k, v in SNAT.items()},
    **{f"LAT3_{k}": (v,) for k, v in FACILITATED.items()},
    "CAT_R": (5068,),
    "CAT_K": (5071,),
    "EAAT_D": (5328,),
    "EAAT_E": (5330,),
    # A separate cysteine boundary applies only in medium containing it.
    "LAT3_C": (5084,),
    "xCT_C": (4931, 3995),  # one extracellular cystine gives two cysteines
    "ALT_A": (4926, 5122, -4109, -5113),
    "ASNS_N": (3903,),
    # Recapture ammonia already released in the mitochondrial fuel
    # calculation. The same nitrogen cannot leave the cell as well.
    "GLUL_Q": (-4874, 3890),
    # NNT converts one matrix NADH to the NADPH needed by P5CS.
    # PYCR1/2 uses the second NADH. This transfers the forward route
    # observed in human glioma (PMC13650111) as a HeLa scenario.
    "P5CS_P": (5122, 4271, 3895, 3897, -3820, 3837, 5126),
    "PHGDH_S": (3839, 3841, 3843),
    "SHMT_G": (3845,),
}
# Ordered ASCT2 exchange. Key is imported then exported. Retain
# the two annotated transport directions and their explicit sodium.
# The rate calculation cancels reciprocal traffic before charging it.
ASCT = dict(
    AQ=5603,
    AS=5604,
    AN=5612,
    AT=5614,
    QA=5618,
    QS=5619,
    QN=5627,
    QT=5629,
    SA=5633,
    SQ=5634,
    SN=5642,
    ST=5644,
    NA=5753,
    NQ=5754,
    NS=5755,
    NT=5764,
    TA=5783,
    TQ=5784,
    TS=5785,
    TN=5793,
)
PAIRS = {"ASCT_" + name: (step,) for name, step in ASCT.items()}

# All 20 cytosolic aminoacyl-tRNA synthetases. Match actual substrates
# and products. The label on MAR05145 mentions Ala but the species are
# Phe, tRNA(phe) and phenylalanyl-tRNA(phe). MAR05144 is a distinct
# formyl transfer and is not an aminoacylation.
CHARGING = {
    f"charge_{k}": (i,)
    for k, i in zip("YARNDCQEGHILKMFPSTWV", (*range(5130, 5144), *range(5145, 5151)), strict=True)
}

# Fast equilibrium in the host between cytosolic and matrix Gln/Glu.
# These are measurements of existing boundary fluxes, never extra pathways.
HOST = {
    "SNAT_Q": (5308,),
    "Q_efflux": (5078,),
    "GLS": (5101, 3892),
    "Asp_exit": (9737,),
    "NH3_exit": (-4874, 4873),
}

# Ribose-5P supply joins PRPS at a common, balanced cytosolic boundary.
# One oxidation makes one R5P, one CO2 and two NADPH. The reverse
# transketolase/transaldolase sequence takes two F6P and one GAP from
# existing fast host equilibria, returning three R5P and no NADPH.
# Both TKT steps and both RPE/RPIA uses consume actual catalytic time.
# Hiatt, doi:10.1172/JCI103540; Saha et al., PMC4104231 Figure S3D.
PENTOSE = {
    "ox_R5": (8971, 4625, 4474, -4352),
    "nonox_R5": (-4404, -4565, -4501, 4477, 4477, -4352, -4352),
}

# PRPP, then de novo synthesis. Each purine is tied
# to TWO formyl-THF inputs by the job matrix in material.py. Prefer the
# cytosolic serine route to avoid importing unlimited formate. This is
# a documented alternative in mitochondrial-pathway-deficient cells
# (Ducker et al., PMC4909566), not a claim about the main HeLa direction.
# The open formate case represents unmodeled mitochondrial provision.
ONE_C = {"serine_C1": (3845, -4442, -4503), "formate_C1": (4338,)}
PRPP = (4052,)
IMP = PRPP + (4406, 4799, 4806, 4808, 4802, -4804, 4810, -4812, 4814, 4038)
AMP = IMP + (4042, -4016, -4412)
GDP = IMP + (4040, 4046, -4020)
UDP = PRPP + (4034, -4050, -4608, 4575, 4577, 4036, -4008)
UTP = UDP + (-4006,)
CTP = UTP + (4194,)
# Structural adenine is stopped at AMP and reactivated at 2 equivalents
# per incorporated A. This prevents an artificial free ATP source.
RNA = {"rA": AMP, "rC": CTP, "rG": GDP + (-4016,), "rU": UTP}
# Reductive equivalents for thioredoxin and DHFR do not earn respiratory ATP.
# The dTMP methyl group comes from a serine via cytosolic SHMT1.
DNA = {
    "dA": AMP + (-4002, 4612, 3931, -4044),
    "dC": CTP + (4028, 4619, 3931, -4670),
    "dG": GDP + (4615, 3931, -4570),
    "dT": UDP + (4621, 3931, -4673, 11398, 3845, 4644, 4333, -4637, -4635),
}
# One complete citrate shuttle per acetyl-CoA. Export mitochondrial
# citrate for cytosolic ACLY in exchange for malate made by MDH1 from
# the returned oxaloacetate. MDH2 regenerates the matrix OAA. Each
# pyruvate generates TWO matrix NADH, one in PDH, one via this shuttle.
PDC = (8746, 20069, 6412, -6409)
ACETYL = (4926,) + PDC + (4145, -125, 4149, 4139, -4141)
MALONYL = (7672, 7673)
# FASN loads one primer and seven extenders. Follow the C16 path
# through all reduction and dehydration steps, skipping C12/C14 release.
FASN = (2150,) + (2151,) * 7 + tuple(i for i in range(2152, 2183) if i not in (2172, 2177))
# Dipalmitoyl-equivalent PC. Replace Human-GEM's tissue-specific species
# mixture by a single acyl class at the two explicit joins in network.py.
# CMP returns to CTP via CMPK1 and NME, not a new drain of cytidine.
MEMBRANE = {
    "FA_entry": (216,),
    "FASN_FA": ACETYL * 8 + MALONYL * 7 + FASN,
    "PC": (217, 217, 479, 493, 589, 597, 625, -4024, -4028),
    "Cho_entry": (-4954,),
    "PCho": (636,),
    "CDP_Cho": (638,),
}
# Cytosolic glutathione. MAR02382 is an effective outward flux with
# no carrier assignment. Its measured efflux is charged *once* against
# intracellular GSH and increases the same external GSH amount.
GLUTATHIONE = {"GSH_make": (4324, 4326), "GSH_exit": (2382,)}
# RNA hydrolysis to reusable 5′ NMP equivalents is an effective boundary.
# Reactivate recovered NMPs using the very same AK, CMPK, GUK and NME
# budgets as de novo synthesis. For AMP the structural ADP is recharged
# at one more ATP equivalent. See the accounting in network.py.
SALVAGE = {
    "reuseA": (-4002,),
    "reuseC": (-4024, -4028),
    "reuseG": (-4020, -4016),
    "reuseU": (-4008, -4006),
}
PATHS = {
    **AMINO,
    **RNA,
    **DNA,
    **MEMBRANE,
    **GLUTATHIONE,
    **SALVAGE,
    **ONE_C,
    **PENTOSE,
    **PAIRS,
    **CHARGING,
    **INTERFACE,
    **HOST,
}
# One PPA1 pool hydrolyzes cytosolic PPi, including at aminoacylation.
# The four equivalents charged by the host include activation to AMP.
PPASE = 3977


def identifier(step):
    return f"MAR{abs(step):05d}"
