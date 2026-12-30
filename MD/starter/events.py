"""Подтверждённые смены двух ядер на траектории одного центра."""
import numpy as np

REASONS = ("end", "gap", "axis_loss", "breakup", "unknown")


def detect_events(labels, episode, min_frames, end_reasons=None):
    """Input is a regular series, with a new segment at every gap or cage change.

    Zero is a valid observation outside both cores. end_reasons has one entry
    per consecutive segment, not per frame. See events.md for conventions.
    """
    s, g = np.asarray(labels), np.asarray(episode)
    if (s.ndim != 1 or s.shape != g.shape or
            (s.size and (s.dtype.kind not in "iuf" or g.dtype.kind not in "iu")) or
            not np.isin(s, (-1, 0, 1)).all()):
        raise ValueError("Need 1D core labels -1,0,+1 and integer episode IDs")
    if (isinstance(min_frames, (bool, np.bool_)) or
            not isinstance(min_frames, (int, np.integer)) or min_frames < 1):
        raise ValueError("min_frames must be a positive integer")
    m = int(min_frames)
    cuts = [0] + (np.flatnonzero(g[1:] != g[:-1]) + 1).tolist()
    if s.size:
        cuts.append(len(s))
    n = len(cuts) - 1
    reasons = ["unknown"] * n if end_reasons is None else list(end_reasons)
    if len(reasons) != n or any(reason not in REASONS for reason in reasons):
        raise ValueError("Give one end reason per contiguous segment")
    visits, events, segments = [], [], []
    for j, (a, b, reason) in enumerate(zip(cuts, cuts[1:], reasons)):
        current = None
        count = 0
        run = 0
        for t in range(a, b):
            state = int(s[t])
            if not state:
                run = 0
                continue
            run = run + 1 if t > a and s[t-1] == state else 1
            if current is not None and state == current["state"]:
                current["last_core"] = t
                continue
            if run != m:
                continue
            start = t - m + 1
            first = current is None
            if not first:
                count += 1
                events.append(dict(segment=j, source=current["state"], target=state,
                                   last_source=current["last_core"], entry=start,
                                   confirmed=t, is_return=count >= 2))
                current.update(outcome="switch", stop=start)
            current = dict(segment=j, state=state, entry=start, confirmed=t,
                           last_core=t, initial=first, outcome=reason, stop=None)
            visits.append(current)
        segments.append(dict(segment=j, episode=int(g[a]), first=a, last=b-1,
                             end_reason=reason, assigned=current is not None,
                             n_switch=count, n_return=max(0, count-1)))
    return dict(segments=segments, visits=visits, events=events,
                n_switch=len(events),
                n_minus_plus=sum(v["source"] == -1 for v in events),
                n_plus_minus=sum(v["source"] == 1 for v in events),
                n_return=sum(v["is_return"] for v in events),
                n_segments_return=sum(v["n_return"] > 0 for v in segments))
