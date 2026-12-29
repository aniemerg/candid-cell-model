"""Nuclear U2AF recognition and subsequent U2 recruitment on two RNA signals.

R03 CPX-1921 Identifiers and Description (ECO:0000353) motivate tracking
intact P26368:Q01081 heterodimers. In vitro substrate competition places
recognition before U2 binding (doi:10.1016/0092-8674(88)90509-0). Purified
U2AF persisted after U2 binding, with initial association observed at 4 °C
without ATP (doi:10.1073/pnas.86.23.9243). Thus retain both in a joint state.

Count factor commitments, never extra RNA. The existing maturation flow
still owns both precursors. Each can signal multiple engagements and a
commitment can outlast its signal. No site counts or splice outcomes.
Use closed cohorts over the short run. At one U input, assume recognition
and recruitment each compete on the 1 T maturation scale. Later release
lumps all return paths. ATP availability for stable binding is implicit.
All sizes and rates are synthetic, with no conversion to seconds.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import transcription as tx
from runs.nuclear_inventory import cell, nucleus


class FactorAccess(Component):
    source = "Assume each available factor can enter up to two engagements per T."
    available: Stock = reads_amount(U)
    capacity = parameter(2 / T, nonnegative=True)
    allocation = share(available, capacity=capacity * available, grant=proportional)


class Recognition(Component):
    source = "CPX-1921 GO:0030628. Pool 3' site recognition by preassembled U2AF."
    precursor: Stock = reads_amount(U)
    auxiliary: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    recognize = flow(source=auxiliary, target=recognized, rate=binding * auxiliary * precursor)


class Recruitment(Component):
    source = "CPX-1921 Description. One U2 and one U2AF remain committed until release."
    auxiliary: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    recruit = cycle(
        rate=loading * recognized * particle,
        per_cycle=[spend(1, recognized), spend(1, particle), form(1, joint)],
        publish_extent=True,
    )
    release = cycle(
        rate=recycling * joint,
        per_cycle=[spend(1, joint), form(1, auxiliary), form(1, particle)],
        publish_extent=True,
    )


free_u2af = cell.stock(nucleus, "free_u2af", U)
free_u2 = cell.stock(nucleus, "free_u2_snrnp", U)
actb_u2af = cell.stock(nucleus, "actb_u2af", U)
aldh2_u2af = cell.stock(nucleus, "aldh2_u2af", U)
actb_u2 = cell.stock(nucleus, "actb_u2af_u2", U)
aldh2_u2 = cell.stock(nucleus, "aldh2_u2af_u2", U)


def cohort(name: str, precursor: Stock, recognized: Stock, joint: Stock):
    return (
        Recognition(precursor=precursor, auxiliary=free_u2af, recognized=recognized)
        .named(f"{name}_recognition"),
        Recruitment(auxiliary=free_u2af, recognized=recognized, particle=free_u2, joint=joint)
        .named(f"{name}_recruit_u2"),
    )


actb, actb_loading = cohort("actb", tx.actb.precursor, actb_u2af, actb_u2)
aldh2, aldh2_loading = cohort("aldh2", tx.aldh2.precursor, aldh2_u2af, aldh2_u2)
parts: tuple[Component, ...] = (
    FactorAccess(available=free_u2af).named("u2af_access"),
    FactorAccess(available=free_u2).named("u2_access"),
    actb, aldh2, actb_loading, aldh2_loading,
)
start: dict[Stock, Quantity] = {
    free_u2af: 1 * U, free_u2: 1 * U,
    actb_u2af: 0 * U, aldh2_u2af: 0 * U, actb_u2: 0 * U, aldh2_u2: 0 * U,
}
