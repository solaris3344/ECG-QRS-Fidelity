"""Parse the German free text of PTB-XL `baseline_drift` into lead names."""
import re

LEADS = ("I", "II", "III", "AVR", "AVL", "AVF", "V1", "V2", "V3", "V4", "V5", "V6")


def parse(text):
    """Tuple of leads, or None if any part of the text is not understood."""
    t = re.sub(r"\s+|!", "", str(text).lower()).replace("starke", "").replace("stark", "")
    found = []
    for part in filter(None, re.split(r"[,;]", t)):
        if part in ("alles", "alle"):
            return LEADS
        ends = part.upper().split("-")
        if len(ends) > 2:
            return None
        ends = [f"V{e}" if re.fullmatch(r"[1-6]", e) and (found and found[-1][0] == "V" or j) else e
                for j, e in enumerate(ends)]
        if any(e not in LEADS for e in ends):
            return None
        a, b = LEADS.index(ends[0]), LEADS.index(ends[-1])
        if b < a:
            return None
        found += LEADS[a:b + 1]
    return tuple(x for x in LEADS if x in found) or None


if __name__ == "__main__":
    for s, want in ((", v6", ("V6",)), ("v1-6,", LEADS[6:]), (", ii-avf", LEADS[1:6]), (", v1,6", ("V1", "V6")),
                    (", drift", None), (", stark", None), (", v4 stark", ("V4",)), (", alles", LEADS), (", v1v6", None),
                    (", 1", None), (", v1,3,4,6", ("V1", "V3", "V4", "V6")), (", i,iii-avf", ("I",) + LEADS[2:6]),
                    (", v7", None), (", i-avr,v&", None), (", v2 - v4", LEADS[7:10])):
        assert parse(s) == want, (s, parse(s), want)
    print("parser ok")
