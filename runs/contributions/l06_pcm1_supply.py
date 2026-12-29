"""Q15154 PCM1. Finite scaffold supply sets shared satellite capacity.

Every satellite route in the cell (C2CD3, CEP290, OFD1, BBS4, TPGS1,
GABARAP, CFAP53 and others) draws on l12_c2cd3_capture.slots, which had
no source or loss. Give that scaffold one supply and one loss per form
and a cargo-independent clustering step, so the amount of PCM1 limits
how many sites those routes compete for.

PMID 12403812 (Dammermann and Merdes 2002, J Cell Biol; antibody
injection, deletion mutants and siRNA in cultured cells): blocking
PCM-1 lowers centrosomal centrin, pericentrin and ninein and disrupts
radial microtubule organization, and dynactin inhibition by dynamitin
has similar effects. Together with the minus-end-directed movement of
PCM-1 granules reported earlier (Kubo et al. 1999, J Cell Biol 147:969,
as recalled, not re-read), read this as newly made PCM1 starting
dispersed and becoming a usable pericentriolar site only through track-
and dynactin-dependent clustering. l01_cep20_pcm1 owns the
FOR20-promoted return and the 0.1/T scatter. This is the
FOR20-independent remainder.

Dispersed plus vacant plus cargo-held sites is no longer fixed. Set the
supply and both losses to zero to recover the fixed-capacity
comparisons described in the cargo modules.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l11_dynactin import dynactin
from runs.contributions.l12_c2cd3_capture import slots
from runs.contributions.l12_talpid3 import remote
from runs.protein_turnover import degradation, synthesis


class PericentriolarClustering(Component):
    source = (
        "PMID 12403812: dynamitin excess mimics PCM-1 inhibition at the "
        "centrosome. Granule dispersal on microtubule or dynactin "
        "disruption is from earlier satellite work as recalled. Qualitative "
        "dependence only, no rate measured. Assumed: saturating in polymer "
        "and in free dynactin with 1 U half effects (the polymer scale is "
        "borrowed from l12_c2cd3_capture). 0.4/T is chosen so that at 1 U "
        "of each the net 0.1/T equals the l01_cep20_pcm1 scatter and about "
        "half of unheld PCM1 is clustered without FOR20. Dynactin is read, "
        "not consumed: the fixed read absorbs dynein engagement, release "
        "after arrival and motor ATP use. Sequestration of free dynactin by "
        "other adaptors therefore slows clustering."
    )
    dispersed: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    half_tracks = parameter(1 * U, within=(0.001, 1000))
    half_motor = parameter(1 * U, within=(0.001, 1000))
    clustering = parameter(0.4 / T, nonnegative=True)
    gather = flow(
        source=dispersed, target=vacant,
        rate=clustering * dispersed * tracks / (half_tracks + tracks) * motor / (half_motor + motor),
        publish_total=True,
    )


# No Translation makes PCM1, so one effective supply enters the dispersed
# form. Assumed 0.05 U/T: with the 0.05/T loss below, unheld PCM1 settles
# near 1 U, the reference scale the cargo modules use for site capacity.
# One U of PCM1 here is one cargo opportunity, not one polypeptide.
pcm1_supply = synthesis(
    remote, 0.05 * U / T,
    source=(
        "Assumed supply of soluble PCM1 site equivalents, lumping "
        "translation, folding and self-association into a cargo-competent "
        "unit. No copy number was found for PCM1 in the hepatocyte "
        "abundance table, so no steady-state rate is derived."
    ),
)
# Borrowed, not converted: PCM1 half-lives of 31.533 and 28.771 h in
# non-dividing primary human hepatocytes (Mathieson et al. 2018, PMID
# 29449567, Data 2 row 3286), whole protein in all forms. The cell has no
# hours-per-T mapping. Assumed 0.05/T (20 T lifetime), slow against the
# 1 to 2 T cargo residences, as the measurement is slow against
# minute-scale satellite exchange. The same coefficient acts on dispersed
# and vacant forms. Cargo-held sites are assumed shielded until release,
# following l01_cep20_pcm1, so held PCM1 adds to the 1 U above. The loss
# lumps proteasomal and autophagic routes. l12_ofd1 removes satellite
# OFD1 and returns its site, so no PCM1 leaves there.
LOSS = (
    "Assumed first-order loss of unheld PCM1. Hepatocyte half-life "
    "about 30 h (PMID 29449567) is borrowed context, not mapped to T."
)
dispersed_loss = degradation(remote, 0.05 / T, source=LOSS)
vacant_loss = degradation(slots, 0.05 / T, source=LOSS)

parts: tuple[Component, ...] = (
    pcm1_supply, dispersed_loss, vacant_loss,
    PericentriolarClustering(
        dispersed=remote, vacant=slots, tracks=polymer, motor=dynactin,
    ).named("l06_pcm1_clustering"),
)
# Compare C2CD3, CEP290 or BBS4 satellite occupancy at matched cargo with
# the supply halved, or with polymer or free dynactin removed. Both stocks
# are declared and started by their owners.
start: dict[Stock, Quantity] = {}
