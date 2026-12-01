# PFP-multi-string
Tool to build the multi-string BWT of a string collection using Prefix-Free Parsing (PFP), optionally together with the Document Array (DA) or the SAP array (Same-As-Previous array).
The SAP array enables the computation of the optBWT variant, which is the multi-string BWT with the minimum number of runs.

### Download and Compile
You need to install the [sdsl library](https://github.com/simongog/sdsl-lite). By default, the `makefile` looks for it in `$(HOME)/include` and `$(HOME)/lib`, which is where sdsl-lite's `install.sh` puts it. If you installed it elsewhere, edit the variables `SDSL_INC` and `SDSL_LIB` in the `makefile`.

```sh
git clone https://github.com/veronicaguerrini/PFP-multi-string
cd PFP-multi-string
make
```
### Usage

To build the multi-string BWT for file *test.fasta* just type
```sh
python3 PFP-multi-string test.fasta
```

The input file cannot contain the characters 0, 1 or 2, which are used internally by the algorithm, and the character '$', which is internally used as end-of-string marker.
The character '$' is the end-of-string symbol in the output multi-string BWT.
The PFP parameters can be modified using the command line options `-w` for the sliding window size and `-p` for the hash modulus.

Using option `--da` it is possible to compute the Document Array at the same time of the multi-string BWT.
```sh
python3 PFP-multi-string --da test.fasta
```

Using option `--sap` it is possible to compute the reduced SAP array at the same time of the multi-string BWT.
```sh
python3 PFP-multi-string --sap test.fasta
```

To build the optBWT variant for file *test.fasta* just type
```sh
python3 PFP-optimal test.fasta
```

### Authors

* Veronica Guerrini
* Felipe A. Louza
* Giovanni Manzini
* Giovanna Rosone
