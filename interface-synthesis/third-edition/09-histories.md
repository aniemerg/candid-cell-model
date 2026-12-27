# Whose chance is it?

*Third edition. [Second edition of this page](../second-edition/09-histories.md). The Python comes from [`examples/ch09_histories`](../../python-framework/examples/ch09_histories/).*

One vesicle brings two receptors to a patch with one vacant place. Does a second receptor double the chance of capture? The answer depends on what the two copies experience together.

## An author who starts from individual events

Use the [individual-occurrence manual](../behavior/stage-a/work/C/manual/draft-01.md). The supplied definitions distinguish delivery from trapping. The following connection and probabilities are invented.

```python
HALF = Fraction(1, 2)

# Chosen once for vesicle V: ½ T or 2 T, equal weights.
delivery_time = uniform((HALF, Fraction(2)))


def willing(receptors: tuple[str, ...]) -> Chance[frozenset[str]]:
    """One attempt for each delivered receptor. Each is independently willing with probability ½."""
    draws = independently({r: uniform((True, False)) for r in receptors})
    return draws.map(lambda drawn: frozenset(r for r, yes in drawn if yes))


def taken_by(together: frozenset[str]) -> Chance[str | Nothing]:
    """One vacant place. If several are willing together, take one uniformly."""
    return uniform(sorted(together)) if together else certain(nothing)


@dataclass(frozen=True)
class History:
    delivered_at: Fraction  # the entire load arrives on patch P together
    attempted_at: Fraction  # ½ T after entry. Each attempt ends even if it fails.
    holder: str | Nothing


def histories(receptors: tuple[str, ...]) -> Chance[History]:
    def after_delivery(at: Fraction) -> Chance[History]:
        return willing(receptors).then(taken_by).map(lambda who: History(at, at + HALF, who))

    return delivery_time.then(after_delivery)


def captured_by(time: Fraction | int, receptors: tuple[str, ...]) -> Fraction:
    """The chance that the place is filled by this time."""
    return histories(receptors).probability(
        lambda h: h.attempted_at <= time and h.holder is not nothing
    )


def won_by(receptor: str, receptors: tuple[str, ...]) -> Fraction:
    """The chance that this receptor ends up holding the place."""
    return histories(receptors).probability(lambda h: h.holder == receptor)
```

Listing every joint outcome gives the chances exactly.

```text
question             one receptor  two receptors
place filled by 1 T  1/4           3/8
place filled by 3 T  1/2           3/4
r1 holds the place   1/2           3/8
r2 holds the place                 3/8
```

By 1 T the vesicle must have arrived early for any attempt to have occurred. With one receptor the chance of capture is ½ × ½ = ¼. With two it is ½ × (1 − ¼) = ⅜. By 3 it is ½ or ¾ respectively. Giving the receptors independent delivery times would permit half a vesicle’s load to arrive alone. Giving a second description of R’s attempt a fresh draw would give one receptor the two-receptor result.

In Python the scope of a draw is the place where it is made. `delivery_time` is drawn once, before the receptors are considered, so they cannot arrive apart. The attempts are keyed by receptor, and a dictionary cannot hold one receptor twice.

## Solve a different question with the same probabilities

An equations author can describe probability over mutually exclusive configurations. For the **same** one-shot assumptions, move half the weight to “delivered” at ½, then at 1 split that weight between a filled and an empty patch. At 2 deliver the remaining half and at 2½ split it by the same conditional rule. Retire failed attempts. For two receptors the final weight on an occupied place is ¾. To ask which receptor won, split that occupied state by identity. Symmetry gives ⅜ to each winner.

That is an editorial translation. In [the submitted equation example](../behavior/stage-a/work/B/01/draft-01.md), the author chose continuous rates instead. In numerical teaching time x, y and z denote the probabilities of undelivered, delivered with a free place, and captured. For a load of n,

```python
class Capture(Component):
    source = "A submitted equation example. Rates are in numerical teaching time."

    undelivered: Variable = reads_variable()  # x
    free_place: Variable = reads_variable()  # y, delivered with a free place
    captured: Variable = reads_variable()  # z

    load = parameter(1)  # n receptors
    rate = parameter(1 / T)  # the unit rate the equations leave unwritten

    x = law(of=undelivered, rate=-rate * undelivered)
    y = law(of=free_place, rate=rate * undelivered - load * rate * free_place)
    z = law(of=captured, rate=load * rate * free_place)


weights = Cell("weights", source="Mutually exclusive configurations of one vesicle and one place.")
x = weights.variable("x", start=1, low=0, high=1)
y = weights.variable("y", start=0, low=0, high=1)
z = weights.variable("z", start=0, low=0, high=1)

capture = Capture(undelivered=x, free_place=y, captured=z)

one_receptor = run(compose(weights, capture), label="load 1", until=1 * T)
two_receptors = one_receptor.with_parameters({capture.load: 2 * each}, label="load 2")
```

The package evaluates the three laws at supplied weights. Their sum is zero in every row, so the laws conserve total probability. The solution over time needs an engine.

```text
supplied weights    load  x′       y′       z′      sum
the start: 1, 0, 0  1     -1 /T    1 /T     0 /T    0 /T
the start: 1, 0, 0  2     -1 /T    1 /T     0 /T    0 /T
½, ½, 0             1     -0.5 /T  0 /T     0.5 /T  0 /T
½, ½, 0             2     -0.5 /T  -0.5 /T  1 /T    0 /T
```

For one receptor the captured probability is 1 − (1 + t) exp(−t). For two it is (1 − exp(−t))². At 1 these are about 0.264 and 0.400. The mismatch with ¼ and ⅜ reflects different assumptions about attempts. Neither result gives a particular downstream process permission to spend 0.400 of an individual receptor.

## Select the participant before choosing its outcome

The [NUDT3 comparison](../parallel/rounds/R04/R04-B-556/review-01.md) exposes a subtle error. One candidate has two possible outcomes and a second has one. In a teaching law that selects one of the two candidates uniformly and then chooses between the first candidate’s outcomes uniformly, the three outcomes have weights ¼, ¼ and ½. Sampling the three descriptions uniformly would make the first candidate win two thirds of the time. The rule must identify both the object of selection and the occasion.

```python
OUTCOMES = {"first": ("first, outcome a", "first, outcome b"), "second": ("second, only outcome",)}

candidate_then_outcome: Chance[str] = uniform(OUTCOMES).then(lambda c: uniform(OUTCOMES[c]))

# The error. Sampling the three descriptions uniformly favors the first candidate.
descriptions_uniformly: Chance[str] = uniform(o for listed in OUTCOMES.values() for o in listed)
```

The first has weights ¼, ¼ and ½. In the second the first candidate wins with chance ⅔.

## What survives a pause?

A decision already made must remain the same for everyone who depends on it. A pending wait needs its start or equivalent progress, its subject, eligibility and what interruption does. A random wait also needs its conditional law. For a wait known to finish at either 1 or 3, reaching 2 without finishing rules out the first possibility. Drawing again from the original pair could schedule an event in the past.

For continuously changing risk, let an author supply a conditional rate λ in inverse time and let the state determine the exposure along the journey. In a model with a single such risk the probability of surviving an interval is exp(−∫λ dt) along the given path. A restart must condition on the actual elapsed history. If another event changes the path, the future rate may change too. A finite list of branch weights does not specify that general rule. This is a proposed mathematical option, beyond what the short [A manual](../behavior/stage-a/work/A/manual/draft-01.md) claims to cover.

Choose explicitly between continuing with the correct conditional distribution and reproducing an already selected trajectory exactly. The second can require saved random choices or equivalent reproducible state that the first does not need.

## What Python forced here

- **A chance is a finite list of outcomes with exact weights.** `then` draws one choice and passes its outcome to the next. The structure of the code is the scope of each draw. [D30](../../python-framework/DECISIONS.md#decisions)
- **“Once for vesicle V” is a position in the code.** The notation said it in words. Here a second delivery draw would need a second call, which a reader can see.
- **A history is a record.** `History` holds when the load was delivered, when the attempt ended and who holds the place. Each question is a condition on that record.
- **The equations hid a unit rate.** x′ = −x cannot be checked for units. The translation adds `rate = parameter(1 / T)`.
- **The two descriptions stay two models.** Nothing in the package claims they agree. The chapter's point is that they do not.
- **Not computed.** The captured probabilities at time 1 from the rate equations. [G21](../../python-framework/DECISIONS.md#what-did-not-translate)
- **Not translated.** What survives a pause, the conditional law of a wait on restart, a continuously changing risk and saved random choices. None has a notation block. [G24](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Jobs and their products](08-products.md) · [Contents](README.md) · [Shared resources →](10-sharing.md)
