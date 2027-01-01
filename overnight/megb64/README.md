# megb() with 64 bins in the tuning search only

This folder holds a speed test on made-up samples. It compares today's megb() with a version whose tuning search uses 64 bins and whose final model uses the usual bins. Each fit uses one core and gives point estimates only. The script changes nothing in the package. It adds `max_bin = 64` to the tuning call in the running session.

- `samples.csv` lists the 36 samples, six of each of six designs, with checks that a sample was rebuilt exactly.
- `designs.R` makes the samples.
- `megb64.R` runs both versions on the rows it is given and writes one file for each sample.

What counts as passing was written before any result was read. The average loss over all areas is at most 2 percent, its one-sided 95 percent upper end is at most 2 percent and no design loses more than 5 percent. The fit must also take at most 0.8 of today's time on average over the designs.
