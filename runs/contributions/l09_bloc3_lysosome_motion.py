"""GP-Q9NQG7-0007040. HPS4 keeps HPS1 alive, and BLOC-3 moves late endosomes.

PMID 12663659 (Nazarian et al. 2003, human and mouse cells, abstract
read): HPS1 and HPS4 form BLOC-3, and cells without HPS4 also lack HPS1.
PMID 16249233 (2005, BLOC-3-deficient mouse fibroblasts, LAMP1-GFP
imaging, abstract read): late endocytic organelles make fewer
microtubule-dependent runs in both directions, with run duration and
speed unchanged, so BLOC-3 helps attachment to motors, directly or not.
Fewer mutant cells show strong perinuclear clustering.

l08_bloc3 used the complex only for RAB32 and RAB38 loading on
melanosomes. In l08_hps1 free HPS1 is now lost faster than free HPS4.
Here the same active_bloc3 pool raises the number of runs of the late
endosomes in l08_kif3, outward with KIF3 and inward with dynein, at the
same ATP cost per run. The central pool feeds chloride delivery in
l11_clcn6 and the peripheral pool takes MCC-CCZ1 conversion.

Supply HPS1 at matched HPS4 of 0 and 1 U and compare BLOC-3, total runs
and the central share. Both directions gain equally, so exchange speeds
up and the balance point moves little. The clustering defect is
therefore not reproduced by this step alone. BLOC-3 is read and kept. It starts
at zero, so the default cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_bloc3 import bloc3
from runs.contributions.l08_kif3 import adp_c, atp_c, central, dy, motor, peripheral


class AssistedAttachment(Component):
    source = (
        "PMID 16249233 for direction in both senses, no ratio in the "
        "abstract. Assume up to 0.5/(U U T) more runs at full BLOC-3, half "
        "of the 1/(U U T) motor law in l08_kif3, with a 1 U half response. "
        "Assume the fibroblast result holds in this cell. Rab9, which "
        "binds BLOC-3 through HPS4 (PMID 20048159, abstract), is not used "
        "because its role in these runs was not tested. One ATP equivalent "
        "per run as in l08_kif3."
    )
    adaptor: Stock = reads_amount(U)
    outward_motor: Stock = reads_amount(U)
    inward_motor: Stock = reads_amount(U)
    central: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    gain = parameter(0.5 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _assist = gain * adaptor / (half + adaptor)
    plus = cycle(rate=_assist * outward_motor * central * atp,
                 per_cycle=[move(1, central, peripheral), move(1, atp, adp)], publish_extent=True)
    minus = cycle(rate=_assist * inward_motor * peripheral * atp,
                  per_cycle=[move(1, peripheral, central), move(1, atp, adp)], publish_extent=True)


parts: tuple[Component, ...] = (
    AssistedAttachment(adaptor=bloc3, outward_motor=motor, inward_motor=dy.active, central=central,
                       peripheral=peripheral, atp=atp_c, adp=adp_c).named("l09_bloc3_endosome_runs"),
)
start: dict[Stock, Quantity] = {}
