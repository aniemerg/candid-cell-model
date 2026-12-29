"""UPB-P56704-Q53G59. WNT3A-engaged receptors recruit KLHL12 to Dishevelled.

PMID 16547521 (Angers et al. 2006, Nat Cell Biol 8:348; cultured
human cells, Xenopus and zebrafish embryos). The KLHL12 and Cullin-3
ligase is recruited to Dishevelled in a Wnt-dependent manner, which
promotes its polyubiquitination and degradation and antagonizes
Wnt and beta-catenin signalling. KLHL12 and WNT3A do not bind each
other. The ligand acts through the engaged receptor.

l09_klhl12 already captures free DVL2 and DVL3 at a Wnt-independent
rate and owns tagging, delivery and processing. Add only the missing
dependence. The state that matters is the WNT3A, FZD and LRP6
receptor of l03_lgr6. The regulated enzyme is active CRL3-KLHL12 of
l09_pef1 and the responding substrates are DVL2 and DVL3. An engaged
receptor adds a second capture channel into the same held complexes,
so more Dishevelled is tagged and less is left for the LRP6 scaffold
of l06_dvl3, FZD4 and PIP5K1B recruitment. It also takes ligase from
SEC31 marking in l09_pef1.

Compare free DVL3, LRP6 priming and coat marking as engaged receptor
varies at matched KLHL12 and Dishevelled. Without WNT3A this module
adds nothing and the basal route is unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_lgr6 import engaged
from runs.contributions.l06_dvl2 import free as dvl2
from runs.contributions.l06_dvl3 import dvl3
from runs.contributions.l09_klhl12 import held, held2
from runs.contributions.l09_pef1 import active


class WntRecruitment(Component):
    source = (
        "PMID 16547521, qualitative. The fold change in association "
        "was not taken from it. Assumed on the illustrative U, T "
        "scale: the engaged receptor is read with a 1 U half effect "
        "and is not held. At saturation the added capture equals the "
        "basal 1/(U T) of l09_klhl12, a doubling. The fixed read "
        "absorbs how the receptor marks Dishevelled, such as its "
        "phosphorylation, which is not resolved. Release, tagging "
        "and processing of the held complex stay with l09_klhl12."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    boost = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    recruit = cycle(rate=boost * ligase * client * signal / (half + signal),
                    per_cycle=[spend(1, ligase), spend(1, client), form(1, complexed)],
                    publish_extent=True)


parts: tuple[Component, ...] = (
    WntRecruitment(ligase=active, client=dvl3, complexed=held,
                   signal=engaged).named("l12_klhl12_wnt3a_dvl3"),
    WntRecruitment(ligase=active, client=dvl2, complexed=held2,
                   signal=engaged).named("l12_klhl12_wnt3a_dvl2"),
)
# No new stock. Held complexes, ligase and both Dishevelled pools are
# declared, started and shared by their owners.
start: dict[Stock, Quantity] = {}
