# Code from the paper on braiding universality in the Haagerup center

This folder contains the code listings of the paper

Thiel, U. (2026). Braiding universality in the Haagerup center. Preprint.

The file `paper_code_listings.jl` contains all code printed in the paper, in the order of the paper. Comments name the section of the paper and the condition of the theorem that the code belongs to. The file `paper_code_listings.txt` is the transcript of a run of this code as printed in the paper.

The code and the transcript belong to TensorCategories.jl v0.9.2, run with OSCAR v1.9.0 and Julia 1.13. With a later version of TensorCategories.jl, compare the output of the script with the transcript to check the computations of the paper.

## Running the script

Start Julia in an environment that contains TensorCategories and OSCAR, for example the environment `tc` from the [setup guide](https://tensorcategories.github.io/TensorCategories.jl/dev/Project/Developing/), and run

```bash
julia --project=@tc paper_code_listings.jl
```

The script prints only the output of `println`. To see the values of the other lines as in the transcript, run the lines one by one in the Julia REPL.

Loading the center of the Haagerup category $\mathcal{H}_3$ with `haagerup_H3_center()` takes about 30 minutes. The center is defined over a number field of degree 48 and is stored as an artifact of TensorCategories.jl, which is downloaded on first use.
