#!/usr/bin/env bash

# --include-partial also collects the finished events of jobs in which other
# events failed. Use it when these jobs are done and will not be run again:
# they are marked with PARTIAL_COLLECTED and then skip the simulation.
usage="$0 fromFolder toFolder [--include-partial]"

fromFolder=$1
toFolder=$2
includePartial=$3
if [ -n "$includePartial" ] && [ "$includePartial" != "--include-partial" ]; then
    echo $usage
    exit 1
fi

if [ -z "$fromFolder" ]
then
    echo $usage
    exit 1
fi
if [ -z "$toFolder" ]
then
    echo $usage
    exit 1
fi

fromFolder=${fromFolder%"/"}
toFolder=${toFolder%"/"}

echo "collecting events from " $fromFolder " to " $toFolder

folderName=`echo $fromFolder | rev | cut -d "/" -f 1 | rev`
target_folder=${toFolder}/${folderName}
mkdir -p ${target_folder}
cp ${fromFolder}/*parameter* ${target_folder}/
target_hydro_folder=${target_folder}/HYDRO_RESULTS
mkdir -p ${target_hydro_folder}
target_urqmd_folder=${target_folder}/URQMD_RESULTS
mkdir -p ${target_urqmd_folder}
target_spvn_folder=${target_folder}/SPVN_RESULTS
mkdir -p ${target_spvn_folder}

hydro_folder_name="hydro_results_"
UrQMD_file_name="particle_list_"
spvn_folder_name="spvn_results_"

# Jobs of different centrality bins can have the same event IDs. A file or
# folder whose name is taken gets the name of its job.
move_without_overwrite() {
    local source=$1 folder=$2 label=$3
    local name target count=0
    [ -e "$source" ] || return 0
    name=$(basename "$source")
    target="$folder/$name"
    while [ -e "$target" ]; do
        target="$folder/${label}_${count}_$name"
        count=$((count + 1))
    done
    mv "$source" "$target"
}

for ijob in `ls --color=none $fromFolder | grep "event_" `;
do
    eventsPath=${fromFolder}/${ijob}
    evId=`echo $ijob | cut -f 2 -d _`
    resultFile=${eventsPath}/RESULTS_${evId}.h5
    partialFile=${eventsPath}/PARTIAL_RESULTS_${evId}.h5
    if [ ! -f ${resultFile} ] && [ -f ${partialFile} ]; then
        if [ -z "$includePartial" ]; then
            echo "${ijob}: some events failed; skipped (see --include-partial)"
            continue
        fi
        # mark first, so that an interruption cannot count its events twice
        touch ${eventsPath}/PARTIAL_COLLECTED || exit 1
        resultFile=${partialFile}
    elif [ ! -f ${resultFile} ]; then
        if [ ! -x ${eventsPath}/collect_events.sh ]; then
            # no results: not finished, or collected before
            continue
        fi
        simFolder=`ls --color=none ${eventsPath} | grep "playground"`
        if [ -z "${simFolder}" ]; then
            # no results: not finished, or collected before
            continue
        fi
        (cd ${eventsPath}
        mkdir -p temp
        ./collect_events.sh ${simFolder} temp
        mv temp/${simFolder}/${simFolder}.h5 RESULTS_${evId}.h5
        )
    fi
    if [ ! -f ${resultFile} ]; then
        echo "${ijob}: no results"
        continue
    fi
    move_without_overwrite ${resultFile} $target_spvn_folder $ijob || exit 1
    for item in ${eventsPath}/temp/playground*/HYDRO_RESULTS/${hydro_folder_name}*; do
        move_without_overwrite "$item" $target_hydro_folder $ijob || exit 1
    done
    for item in ${eventsPath}/temp/playground*/URQMD_RESULTS/${UrQMD_file_name}*; do
        move_without_overwrite "$item" $target_urqmd_folder $ijob || exit 1
    done
done

if [ -f ${target_folder}/${folderName}.h5 ]; then
    mv ${target_folder}/${folderName}.h5 ${target_spvn_folder}
fi
# combine in the target folder, so that several runs can be collected at the
# same time; if this fails, the results stay in SPVN_RESULTS, and collecting
# again retries
combineScript=`pwd`/combine_multiple_hdf5.py
rm -f ${target_folder}/SPVN_RESULTS.h5
if ! (cd ${target_folder} && ${combineScript} SPVN_RESULTS); then
    echo "combining the results failed; they are kept in ${target_spvn_folder}"
    exit 1
fi
mv ${target_folder}/SPVN_RESULTS.h5 ${target_folder}/${folderName}.h5 || exit 1
rm -fr $target_spvn_folder
