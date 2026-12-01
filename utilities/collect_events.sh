#!/usr/bin/env bash

usage="$0 fromFolder toFolder"

fromFolder=$1
toFolder=$2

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
cp ${fromFolder}/parameters_dict_*.py ${target_folder}/
cp -r ${fromFolder}/model_parameters ${target_folder}/
target_hydro_folder=${target_folder}/HYDRO_RESULTS
mkdir -p ${target_hydro_folder}
target_urqmd_folder=${target_folder}/URQMD_RESULTS
mkdir -p ${target_urqmd_folder}
target_spvn_folder=${target_folder}/SPVN_RESULTS
mkdir -p ${target_spvn_folder}

event_folder_name="EVENT_RESULTS_"
hydro_folder_name="hydro_results_"
UrQMD_file_name="particle_list_"
spvn_folder_name="spvn_results_"

# move a file into a folder without replacing a file of the same name, which
# another job or an earlier collection may have put there
move_without_overwrite() {
    local source=$1 folder=$2 label=$3
    local name target count=0
    name=$(basename "$source")
    target="$folder/$name"
    while [ -e "$target" ]; do
        target="$folder/${label}_${count}_$name"
        count=$((count + 1))
    done
    mv "$source" "$target"
}

total_eventNum=0
collected_eventNum=0
for ijob in `ls --color=none $fromFolder | grep "event" `;
do
    eventsPath=${fromFolder}/${ijob}
    for iev in `ls --color=none $eventsPath | grep $event_folder_name`
    do
        echo $iev
        event_id=`echo $iev | rev | cut -f 1 -d "_" | rev`
        hydro_folder="${eventsPath}/${iev}/${hydro_folder_name}*${event_id}/"
        hydrostatus=false
        if [ -d $hydro_folder ]; then
            hydrostatus1=`tail -n 1 ${eventsPath}/${iev}/${hydro_folder_name}*${event_id}/run.log | cut -f 4 -d " "`
            echo $hydrostatus1
            if [ "$hydrostatus1" == "Finished." ]; then
                hydrostatus=true
            fi
        fi
        if [ -a ${eventsPath}/${iev}/${spvn_folder_name}*${event_id}.h5 ]; then
            if [ "$hydrostatus" = true ]; then
                mv ${eventsPath}/${iev}/${hydro_folder_name}*${event_id} $target_hydro_folder
            fi
            for urqmd_file in "${eventsPath}/${iev}/${UrQMD_file_name}"*"${event_id}".{bin,gz}; do
                if [ -f "$urqmd_file" ]; then
                    move_without_overwrite "$urqmd_file" "$target_urqmd_folder" "$ijob" || exit 1
                fi
            done
            move_without_overwrite ${eventsPath}/${iev}/${spvn_folder_name}*${event_id}.h5 "$target_spvn_folder" "$ijob" || exit 1
            ((collected_eventNum++))
        fi
        ((total_eventNum++))
    done
done

echo "Collected events number: " $collected_eventNum " out of " $total_eventNum

if [ -f ${target_folder}/${folderName}.h5 ]; then
    move_without_overwrite "${target_folder}/${folderName}.h5" "${target_spvn_folder}" "combined" || exit 1
fi
if [ -z "$(find "$target_spvn_folder" -name '*.h5' -print -quit)" ]; then
    echo "no results to combine"
    rmdir "$target_spvn_folder"
    exit 0
fi
# if combining fails, the results stay in SPVN_RESULTS, and collecting again
# retries
combineScript=`pwd`/combine_multiple_hdf5.py
rm -f ${target_folder}/SPVN_RESULTS.h5
if ! (cd ${target_folder} && "${combineScript}" SPVN_RESULTS); then
    echo "combining the results failed; they are kept in ${target_spvn_folder}"
    exit 1
fi
mv ${target_folder}/SPVN_RESULTS.h5 ${target_folder}/${folderName}.h5 || exit 1
rm -fr $target_spvn_folder
