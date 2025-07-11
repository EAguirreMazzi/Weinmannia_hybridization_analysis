````Guide to create a docker image```
```First creae the Dockerfile and put in the WD```
```then run to build the image:```
docker build -t hybritools .
```to launch test the image:```
docker run -it -p 80:80 docker.io/library/hybritools
```to upload to dockerhub:``
docker tag hybritools eduar2/hybritools
```login to docker hub```
docker login
```Username: eduar2```
```Password: diamondsamadhi```

```push the image```
docker push eduar2/hybritools

docker run -it -p 80:80 eduar2/hybritools