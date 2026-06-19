for (( i=0; i < 9; i++ ))
do
    cp models/pseudoacoustics.geo models/pseudoacoustics_000_2$i.geo
    taskset -c 2 ./gcm3d --task tasks/tests/pseudoacoustics_000_2$i.xml
    rm models/pseudoacoustics_000_2$i.geo
done

