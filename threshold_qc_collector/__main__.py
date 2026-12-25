import argparse
import sys

import qc_collector_core

import threshold_qc_collector.config as config
import threshold_qc_collector.core as core
import threshold_qc_collector.index as index


def main() -> int:
    parser = argparse.ArgumentParser(description='Collect QC data from the threshold pipeline')
    qc_collector_core.add_arguments(parser)
    args = parser.parse_args()

    return qc_collector_core.run(
        args,
        load_config=config.load_config,
        scan=core.scan,
        collect_outputs=core.collect_outputs,
        before_collect=core.before_collect,
        after_collect=core.after_collect,
        output_paths=core.output_paths,
        can_collect=core.can_collect,
        after_delete=index.write_index,
    )


if __name__ == '__main__':
    sys.exit(main())
