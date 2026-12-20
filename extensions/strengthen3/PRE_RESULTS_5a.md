# 5a: flow and power, recorded before any method output was computed

* 1879 LVH candidates (Georgia 1232, Chapman-Shaoxing 15, Ningbo 632), all files checked by SHA-256; counts equal the official label table.
* Excluded 28: Georgia 7 duplicates within the source, 7 not 5000 samples at 500 Hz, 1 non-finite; Chapman + Ningbo 6 constant lead,
  3 fewer than three R peaks, 2 non-finite, 2 sex unknown. No candidate matched a PTB-XL record.
* Included **1851**: Georgia 1217, Chapman + Ningbo 634. Strong own wander (sensitivity analysis): 43 and 23.
* Power at the first Holm step, PTB-XL inputs, combined set (details in `tables/task5a_power_final.csv`):
  H1 above 99% for all four models. H2: LANL above 99%, Vanilla NL 99%, **Vanilla L 54%** (93% if the true difference is zero), **DeepFilter 0%**.
  With doubled variance H2 falls to 89%, 81%, 26% and 0%. H3 above 99%.
* A negative H2 result for Vanilla L would therefore be inconclusive, and DeepFilter is expected to fail.
