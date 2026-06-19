for (( i=0; i < 9; i++ ))
do
    cp models/pseudoacoustics.geo models/pseudoacoustics_000_3$i.geo
    taskset -c 3 ./gcm3d --task tasks/tests/pseudoacoustics_000_3$i.xml
    rm models/pseudoacoustics_000_3$i.geo
done

