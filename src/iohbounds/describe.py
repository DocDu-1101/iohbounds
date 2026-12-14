"""Methods text for a computation rule, written from the same object that does the computation.

:func:`describe_rule` turns a :class:`~iohbounds.coverage.Rule` into a paragraph that can go
into the methods section of a paper; :func:`describe_indicator` adds the three-way
classification of a duration-threshold indicator. Because the text is generated from the
rule itself, a reported description cannot drift from the computation that produced the
numbers.

>>> from iohbounds import RESEARCH_15
>>> print(describe_rule(RESEARCH_15))  # doctest: +NORMALIZE_WHITESPACE
Readings with a missing mean arterial pressure (MAP) or a MAP outside 20 to 200 mmHg were
removed as artifacts. Readings were used if their exact time lay within the time window, both
ends included. Several readings of one source at the same time point were reduced to one
value: the median of the directly recorded MAP values, or of the MAP values derived from
systolic and diastolic pressure where none was recorded directly. Each case used one
source for the whole window: the arterial line if the case had at least 10 arterial
readings in the window (counted after artifact removal and before readings at the same
time point were reduced), otherwise the cuff. Each value counted from its time point until
the next time point, for at most 15 minutes and never beyond the end of the window. Time
covered by no value was counted as uncovered; no value was assumed there.
"""
from __future__ import annotations

from .coverage import Rule


def _g(x) -> str:
    """Number without a trailing ``.0``."""
    return f"{x:g}"


def _minutes(x) -> str:
    return f"{_g(x)} minute" + ("" if float(x) == 1.0 else "s")


def describe_rule(rule: Rule) -> str:
    """A methods paragraph that states every choice of ``rule`` (see the module example)."""
    s = [f"Readings with a missing mean arterial pressure (MAP) or a MAP outside {_g(rule.lo)} to "
         f"{_g(rule.hi)} mmHg were removed as artifacts."]
    if rule.spike_mmhg is not None:
        s.append(f"A reading more than {_g(rule.spike_mmhg)} mmHg above both neighboring readings of "
                 f"the same source, or more than {_g(rule.spike_mmhg)} mmHg below both, was removed "
                 f"as a spike when both neighbors lay within {_minutes(rule.spike_gap_min)} of it; "
                 "the first and last reading of each source were kept, and all spikes were identified "
                 "before any was removed.")
    if rule.running_median_n is not None:
        s.append("The values of each source were then replaced by a running median of "
                 f"{int(rule.running_median_n)} consecutive readings centered on each reading, "
                 "whatever the time between them (a shorter, symmetric window near the first and "
                 "last reading).")
    if rule.spike_mmhg is not None or rule.running_median_n is not None:
        s.append("These steps used the whole record of the case, before it was restricted to the "
                 "time window.")
    s.append("Readings were used if their exact time lay within the time window, both ends "
             "included.")
    if rule.floor_minute:
        s.append("Reading times were then rounded down to the whole minute.")
    s.append("Several readings of one source at the same time point were reduced to one value: the "
             "median of the directly recorded MAP values, or of the MAP values derived from systolic "
             "and diastolic pressure where none was recorded directly.")
    carry = _minutes(rule.carry_min)
    if rule.source == "case":
        s.append("Each case used one source for the whole window: the arterial line if the case had "
                 f"at least {rule.art_min} arterial readings in the window (counted after artifact "
                 "removal and before readings at the same time point were reduced), otherwise the cuff.")
    elif rule.source == "time":
        s.append("At each time point, the arterial value was used where one existed, otherwise the "
                 "cuff value.")
    elif rule.order == "combine":
        if rule.median_min is None:
            s.append("At each time point, the higher of the arterial and cuff values was used.")
    else:
        s.append("Each source was carried forward on its own, each value counting until the next "
                 f"reading of its source, for at most {carry} and never beyond the end of the "
                 "window; at every instant the higher of the two carried values was used.")
    if rule.median_min is not None:
        who = ("In cases that used the arterial line, the" if rule.source == "case" else "The")
        start = ("the whole minute that contains the start of the time window" if rule.floor_minute
                 else "the start of the time window")
        s.append(f"{who} arterial series was replaced by medians over consecutive "
                 f"{_g(rule.median_min)}-minute windows")
        if rule.median_phase_min:
            s[-1] += (f" starting {_minutes(rule.median_phase_min)} after {start}, with a shorter "
                      "window before that point")
        else:
            s[-1] += f" starting at {start}"
        s[-1] += "; the last window ended at the end of the time window."
        s.append("A median window was used only if at least one arterial reading fell inside it and "
                 f"the arterial record covered at least {_minutes(rule.median_obs_min)} of it, each "
                 f"arterial reading counting for at most {_minutes(rule.median_carry_min)}; its value "
                 "was the median of the arterial readings inside it, and it covered its own window "
                 "only, without carry-forward.")
        cuff = "In cases that used the cuff, each" if rule.source == "case" else "Each"
        if rule.source == "case":
            s.append(f"{cuff} cuff value counted from its time point until the next time point, for "
                     f"at most {carry} and never beyond the end of the window.")
        else:
            s.append("Cuff values were combined with the medians, the higher value counting where both "
                     f"existed, and each cuff value counted until the next cuff value, for at most "
                     f"{carry}, never beyond the end of the window and never into a median window; a "
                     "cuff value whose first minute (or the time to the next cuff value, if shorter) "
                     "lay wholly inside a median window with a higher median was not carried forward.")
    elif rule.order == "combine":
        s.append(f"Each value counted from its time point until the next time point, for at most "
                 f"{carry} and never beyond the end of the window.")
    s.append("Time covered by no value was counted as uncovered; no value was assumed there.")
    return " ".join(s)


def describe_indicator(limit: float = 15.0, theta: float = 65.0, strict: bool = True) -> str:
    """The three-way classification of a duration-threshold indicator, in words.

    >>> print(describe_indicator())  # doctest: +NORMALIZE_WHITESPACE
    For each case, the minutes covered by a value below 65 mmHg (H) and the uncovered minutes
    (U) were counted. A case was classified as flagged if H was more than 15 minutes, as not
    flagged if H + U was at most 15 minutes, so that the case would not be flagged even if
    every uncovered minute had been below 65 mmHg, and as indeterminate otherwise.
    """
    if strict:
        flag, noflag = f"more than {_minutes(limit)}", f"at most {_minutes(limit)}"
    else:
        flag, noflag = f"at least {_minutes(limit)}", f"less than {_minutes(limit)}"
    return (f"For each case, the minutes covered by a value below {_g(theta)} mmHg (H) and the "
            f"uncovered minutes (U) were counted. A case was classified as flagged if H was {flag}, "
            f"as not flagged if H + U was {noflag}, so that the case would not be flagged even if "
            f"every uncovered minute had been below {_g(theta)} mmHg, and as indeterminate otherwise.")


__all__ = ["describe_rule", "describe_indicator"]
