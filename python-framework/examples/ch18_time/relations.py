"""The same patch as relationships contributed to one problem."""

from cellmodel import (
    Component,
    T,
    U,
    Variable,
    balance,
    law,
    parameter,
    reads_variable,
)


class PumpLaw(Component):
    source = "The pump author's relation. The rate is a teaching choice."

    pumped: Variable = reads_variable(U)  # P

    v = parameter(1 * U / T)  # the selected pump rate

    pumping = law(of=pumped, rate=v)  # dP/dt = v


class ReturnLaw(Component):
    source = "The return author's relation."

    returned: Variable = reads_variable(U)  # R
    reticulum: Variable = reads_variable(U)  # S

    fraction = parameter(0.5 / T)

    returning = law(of=returned, rate=fraction * reticulum)  # dR/dt = S/2


class Balances(Component):
    source = "The shared balances. Each holding is defined by its signed transfers."

    cytoplasm: Variable = reads_variable(U)  # C
    reticulum: Variable = reads_variable(U)  # S
    pumped: Variable = reads_variable(U)
    returned: Variable = reads_variable(U)

    cytoplasm_balance = balance(cytoplasm, 8 * U - pumped + returned)  # C = 8 − P + R
    reticulum_balance = balance(reticulum, 2 * U + pumped - returned)  # S = 2 + P − R
