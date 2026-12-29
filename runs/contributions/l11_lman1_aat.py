"""Compare procathepsin delivery and polarized SERPINA1 export at
fixed LMAN1 and increasing folded alpha-1 antitrypsin. One accessible
Man9 site per chain, other sites buffered. Each exported G0 requires
two UDP-GlcNAc and releases two UDP and six mannoses. Include bound
through arrived in lectin totals and the Man4 state in MAN2A1 totals.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lman_ctsc import ProcathepsinTransport, active, empty, forward
from runs.contributions.l02_loop_export import MannoseCut, CisGolgiMannose, man1b1, golgi_sugar, active as man1a1
from runs.contributions.l02_mgat1 import GnTOne, active as mgat1, stored, lumen, udp
from runs.contributions.l02_mgat2 import GnTII, hydrolase, active as mgat2
from runs.contributions.l02_fut8_sort import bare
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AatExport(ProcathepsinTransport):
    source = (
        "P49257 PMID 18283111 conformation and carbohydrate-dependent "
        "ERGIC-53 recognition of AAT. Select receptor-dependent export "
        "of a folded chain, borrow CTSC unit encounter and ERGIC release "
        "with one occupied lectin per cargo. Keep existing COPI return. "
        "Hepatocyte 2.81 million copies (PMID 35579278 row 4441) and "
        "247.415/336.104 h (PMID 29449567 row 2423) do not set sites or T."
    )


class AatMedialTrim(Component):
    source = (
        "Use the l02_loop_export Man9 route through MGAT1, select "
        "MAN2A1 before MGAT2 (PMC5939069). Match l02_man2a two "
        "0.5 T unit steps with shared free enzyme and its allocation. "
        "Assume no MGAT3 interception and buffered water. Use native "
        "Golgi enzyme and donor pools throughout, with dilute cargo."
    )
    enzyme: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    first = cycle(rate=capture * enzyme * five,
                  per_cycle=[move(1, five, four), spend(1, enzyme), form(1, sugar)])
    second = cycle(rate=turnover * four,
                   per_cycle=[move(1, four, three), form(1, enzyme), form(1, sugar)], publish_extent=True)


client, bound, loaded, outbound, arrived, released = transit = tuple(
    cell.stock(cytosol, prefix + "_serpina1_m9", U) for prefix in (
        "er", "er_lman1", "copii_lman1", "outbound_lman1", "ergic_lman1", "ergic",
    )
)
nine, eight, five, primed, held, three = glycans = tuple(
    golgi_stock("serpina1_" + label) for label in (
        "m9", "m8b", "m5", "glcnac_m5", "man2a1_glcnac_m4", "glcnac_m3",
    )
)
parts: tuple[Component, ...] = (
    AatExport(lectin=active, client=client, held=bound, arrived=arrived,
              empty=empty, released=released, golgi=nine),
    forward.Budding(cargo=bound, capacity=forward.free, loaded=loaded,
                    outbound=outbound, arrived=arrived).named("serpina1_export"),
    MannoseCut(enzyme=man1b1, substrate=nine, product=eight, mannose=golgi_sugar).named("aat_man1b1"),
    # MAN1B1 here and MAN1C1 in l02_man1c1 both draw on Golgi Man9.
    Access(pool=nine).named("serpina1_m9_partition"),
    CisGolgiMannose(enzyme=man1a1, substrate=eight, product=five, sugar=golgi_sugar).named("aat_man1a1"),
    GnTOne(enzyme=mgat1, manganese=stored, donor=lumen, site=five, product=primed, released=udp).named("aat_mgat1"),
    AatMedialTrim(enzyme=hydrolase, five=primed, four=held, three=three, sugar=golgi_sugar),
    GnTII(active=mgat2, donor=lumen, substrate=three, product=bare, released=udp, ks=1 * U).named("aat_mgat2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*transit, *glycans)}
