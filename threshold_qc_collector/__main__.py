import argparse
import sys

import qc_collector_core

import threshold_qc_collector.core as core


def main() -> int:
    parser = argparse.ArgumentParser(description='Collect QC data from the threshold pipeline')
    qc_collector_core.add_arguments(parser)
    args = parser.parse_args()

    return qc_collector_core.run(
        args,
        load_config=qc_collector_core.load_config,
        scan=core.scan,
        collect_outputs=core.collect_outputs,
        before_collect=core.before_collect,
        after_collect=core.after_collect,
    )


if __name__ == '__main__':
    sys.exit(main())
