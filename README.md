
# Triaging the Crick Linkage Lethality Target List

## Aim 

To identify targets for the Crick collaboration that are unprecedented and that fulfill our developability criteria. 


## Deliverables
* Gene list for BD

## Stakeholders
* Targeted Sciences
* BD

## Reproducibility

:white_check_mark: Code repository (GitHub)

:x: Software Container (Docker)

:white_check_mark: Workflow engine (Targets)

:x: Dataset Documentation (Confluence)

:x: Dataset Storage (BigQuery)


## Directory Organization
* input: Input files
* output: Output files
* code: all code


# Requirements

Please note, that the datasets involved are large and you are advised to run this on a dedicated machine (not your laptop).

## Protocol

```{sh}
nohup Rscript 00_run_targets.R > batch_render_windows.log 2>&1 &
```


## Release History
* 0.0.1
	* Work in progress


## Authors

Max Salm - max.salm@bicycletx.com






