"""Compare RNF43 access and Wnt receptor retention at fixed RSPO1.
Each loaded neck retains one clathrin unit and each neck one
GTP-loaded dynamin. Count the stimulated cohort as one LGR5, RSPO1,
WNT3A, Frizzled and LRP6 through sorting. Stop before proteolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lgr5 import receptor, pair
from runs.contributions.l03_lgr6 import engaged
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_serpinb13 import loaded, idle, gdp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WntRecruitment(Component):
    source = (
        "PMID 22473993 HEK293 LGR5 cointernalization with WNT3A, "
        "FZD5 and LRP6 upon RSPO1 stimulation. Select FZD5 in this "
        "pulse. Assume 1:1 encounter of preoccupied units, exclusion "
        "of RNF43, and l02_lgr5 recognition rates."
    )
    ligand_pair: Stock = reads_amount(U)
    wnt: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * ligand_pair * wnt,
                 per_cycle=[move(1, ligand_pair, complexed), spend(1, wnt)])
    leave = cycle(rate=escape * complexed,
                  per_cycle=[move(1, complexed, ligand_pair), form(1, wnt)])


class LgrFiveTransit(Component):
    source = (
        "PMID 23439653 constitutive TGN traffic and PMID 22473993 "
        "stimulated degradative sorting. Select distinct fates, assume "
        "shared clathrin and DNM2, one representative GTP per event, "
        "rapid uncoating then 2 T endosomal transit. Borrow ET-B unit "
        "recruitment and 1 T scission. Water buffered."
    )
    surface: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    neck: Stock = reads_amount(U)
    entered: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    scission = parameter(1 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=capture * surface * coat * motor,
                 per_cycle=[move(1, surface, neck), spend(1, coat), spend(1, motor)])
    bud = cycle(rate=scission * neck, per_cycle=[move(1, neck, entered), form(1, coat),
                                                form(1, idle), form(1, gdp), form(1, pi)])
    sort = cycle(rate=transit * entered, per_cycle=[move(1, entered, target)], publish_extent=True)


complexed, bare, stimulated, inside, internal, tgn, late = states = tuple(
    cell.stock(cytosol, "lgr5_" + name, U) for name in (
        "rspo1_wnt3a_fzd5_lrp6", "neck", "wnt_neck", "endosome", "wnt_endosome", "tgn", "wnt_late",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=receptor).named("lgr5_occupancy_or_uptake"),
    Access(pool=complexed).named("lgr5_wnt_escape_or_uptake"),
    WntRecruitment(ligand_pair=pair, wnt=engaged, complexed=complexed),
    *(LgrFiveTransit(surface=s, coat=lattice, motor=loaded, neck=n, entered=e, target=t,
                     idle=idle, gdp=gdp, pi=phosphate_c).named(label)
      for s, n, e, t, label in ((receptor, bare, inside, tgn, "lgr5_return"),
                                (complexed, stimulated, internal, late, "lgr5_wnt_sort"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
