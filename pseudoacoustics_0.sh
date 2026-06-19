for (( i=0; i < 9; i++ ))
do
    cp models/pseudoacoustics.geo models/pseudoacoustics_000_0$i.geo
    taskset -c 0 ./gcm3d --task tasks/tests/pseudoacoustics_000_0$i.xml
    rm models/pseudoacoustics_000_0$i.geo
done

