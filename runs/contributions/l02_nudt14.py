"""Competing cytosolic NUDT14 substrates link glycogen to nucleotide salvage.

O95848 RHEA:29555, PMID 12429023 mammalian UDP-glucose hydrolysis.
O95848 and PMID 38635563 also support ADP-ribose hydrolysis. Use
only linear ADP-ribose as in NUDT5. Model a single accessible pool
of catalytic sites, permissive metal availability, buffered protons
and excess water.

Measured substrate preference, replacing the equal half-points and
equal turnover this file previously called unknown. Heyen, Tagliabracci,
Zhai and Roach 2009, Biochem Biophys Res Commun 390(4):1414-8,
doi:10.1016/j.bbrc.2009.11.007, PMID 19896456: recombinant mouse
UGPPase (Nudt14) converted beta-32P UDP-glucose to 32P glucose
1-phosphate and UMP, was also active toward ADP-ribose, depended on
Mg2+, was most active above pH 8, and gave Km about 4 mM for
UDP-glucose and about 0.3 mM for ADP-ribose with about 20-fold higher
Vmax/Km for ADP-ribose. Measured in the mouse enzyme and borrowed for
human O95848. The same report found the solution dimer unchanged by
glucose 1-phosphate or UDP-glucose, which is why no product inhibition
is written here.

Units. Borrow the 100 micromolar per U mapping l10_nudt22 uses for
nucleotide salvage, giving half-points of 40 U for UDP-glucose and 3 U
for ADP-ribose. The branch turnovers follow from the measured
specificity: (1.5/T)/(3 U) over (1/T)/(40 U) is 20, the reported
Vmax/Km ratio, so the ribose branch takes 1.5/T where the glucose
branch takes 1/T. Only that ratio is measured. The 1/T magnitude stays
assumed and absorbs the unreported kcat, the enzyme concentration
behind 0.25 U of sites, and any metal or pH limitation in the cytosol.

What another component sees. On one shared scale NUDT14 is a weak
UDP-glucose hydrolase: at 1 U donor it runs at about 1/40 of its
maximum, while the 0.165 U half-point NUDT22 carries in l10_nudt22 puts
that enzyme near saturation, so NUDT22 and not NUDT14 is the dominant
Nudix drain on the pool l10_glycogen owns, and GYS1, GYS2, GYG1, UGCG
and the ER and Golgi donors keep correspondingly more of it. NUDT14
instead answers to the ADP-ribose state: a PARP, tankyrase or sirtuin
pulse into the pool l05_adprm owns now occupies most of these sites,
sending AMP to the adenylate pool l05_dtd1 owns and ribose 5-phosphate
to PRPS1 and PRPS2, and lowering UDP-glucose hydrolysis further while
it lasts. Implemented and parsed only, not exercised.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_dolichol import ump
from runs.contributions.l05_adprm import adpr, r5p
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l10_glycogen import udp_glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class NudixPartition(Component):
    source = (
        "Mutually exclusive binding at one site, saturating Mg and buffered "
        "protons. Half-points 40 U and 3 U from the measured Km of 4 mM and "
        "0.3 mM (PMID 19896456, mouse enzyme) at 100 micromolar per U. The "
        "1/T and 1.5/T branch turnovers reproduce the measured 20-fold "
        "Vmax/Km preference for ADP-ribose; their size is assumed. Reuse "
        "the hepatic UDP-glucose and NUDT5 ADP-ribose allocations."
    )
    enzyme: Stock = reads_amount(U)
    udpg: Stock = reads_amount(U)
    adpr: Stock = reads_amount(U)
    g1p: Stock = reads_amount(U)
    r5p: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    sugar_half = parameter(40 * U, within=(0.001, 1000))
    ribose_half = parameter(3 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    ribose_turnover = parameter(1.5 / T, nonnegative=True)
    # Denominator is at least 1, so neither branch divides by an empty pool.
    _sites = enzyme / (1 + udpg / sugar_half + adpr / ribose_half)
    cleave_glucose = cycle(rate=turnover * _sites * udpg / sugar_half,
                          per_cycle=[move(1, udpg, g1p), form(1, ump)], publish_extent=True)
    cleave_ribose = cycle(rate=ribose_turnover * _sites * adpr / ribose_half,
                         per_cycle=[move(1, adpr, r5p), form(1, amp)], publish_extent=True)


active = cell.stock(cytosol, "active_nudt14", U)
route = NudixPartition(enzyme=active, udpg=udp_glucose, adpr=adpr, g1p=g1p, r5p=r5p, ump=ump, amp=amp)
# NUDT14 forms a 2-chain enzyme. Mature NUDT14 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
nudt14_assembly = homomer(
    "NUDT14", cytosol, active, ((1, 1, 2),),
    particles=False, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB O95848 (NUDT14), RHEA:29555, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free NUDT14 chains for the assembly route.
expression_birth = expression_sources.supply(
    "NUDT14", nudt14_assembly.chain, 0.025 * U / T,
    source='Assume steady 0.25 U like ADPRM.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Assume 10 T residence across donor pulses."),
)
# Compare GYS1 and PGM1 extent across NUDT14 supply at matched UDPG
# and ADPR inputs, and now across ADP-ribose input alone at fixed
# NUDT14, which is where the measured preference acts. One hexose or
# pentose phosphate and one nucleotide monophosphate return per event,
# retaining both phosphate groups and the catalyst.
start: dict[Stock, Quantity] = {active: 0.25 * U}
start.update(expression_birth.start)
parts = (*parts, *nudt14_assembly.parts)
start.update(nudt14_assembly.start)
