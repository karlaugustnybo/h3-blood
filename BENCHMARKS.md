# Benchmarks

| average speedup over nine shapes | geometric mean | median | lowest | highest |
|---|---|---|---|---|
| against h3o | **117x** | 67x | 5.8x | 3,253x |
| against H3 | **118x** | 54x | 6.9x | 25,987x |

The averages are worked out from the rounded times below, so an end of a range can differ a little from its row.

From a Shapely polygon to a sorted NumPy array at resolution 7, validation included. One thread, best time, measured on
26 December 2026 on an 8 GB M1 in ordinary desktop use. The three libraries took turns, and gave the same cells for
every shape.

| shape | cells | h3cover, ms | h3o (h3ronpy 0.22), ms | H3 4.5 (h3-py), ms | speedup over h3o | over H3 |
|---|---|---|---|---|---|---|
| tiny, 12 corners | 6 | 0.0084 | 0.049 | 0.16 | 5.9x | 19x |
| small, 40 corners | 391 | 0.035 | 1.70 | 0.92 | 49x | 27x |
| small coast, 5,000 corners | 351 | 0.16 | 10.5 | 8.59 | 65x | 53x |
| small spikes, 2,000 corners | 657 | 1.38 | 18.7 | 9.58 | 14x | 6.9x |
| medium, 300 corners | 17,127 | 1.34 | 90.1 | 76.6 | 67x | 57x |
| medium coast, 20,000 corners | 17,387 | 0.67 | 275 | 907 | 412x | 1,359x |
| 400 islands, 20,000 corners | 49,251 | 6.25 | 20,331 | 186 | 3,251x | 30x |
| large, 12 corners | 286,498 | 0.79 | 88.7 | 304 | 112x | 383x |
| large coast, 100,000 corners | 273,648 | 3.74 | 5,974 | 97,191 | 1,599x | 26,021x |

These are the nearest functions the other two offer: `geometry_to_cells` with `ContainmentMode.Covers`, and
`h3shape_to_cells_experimental` with `contain="overlap"`. They do not refuse the same shapes. H3 gets the shape
already converted to its own form. The three times above 5 seconds are from a single run.

The spikes gain least against H3. Their long thin edges give some 50,000 to 62,000 pairs of edges whose boxes really
overlap, and comparing these pairs one by one to see that the shape is valid takes about 70% of the time.

One call uses one thread. Covering 400 coasts of 5,000 corners took 139 ms from one thread and 56 ms from four, 2.5
times as fast. An earlier run, under load, gave 1.7 times.
