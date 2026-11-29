Docker
======

Using iEBE-MUSIC vis Docker:

Docker is a software tool that allows one to deploy an application in a
portable environment. A docker "image" can be created for the application,
allowing any user to run a docker "container" from this image.

1. Build a new Docker image
Pass the branch or tag to build as ``IEBE_MUSIC_REF``. This example builds
the ``dev`` branch.

.. code-block:: bash

    docker build --build-arg IEBE_MUSIC_REF=dev \
        -f docker/Dockerfile_osg -t iebe-music:osg-local docker

2. Run iEBE-MUSIC
The docker container has ready compiled all the software packages for iEBE-MUSIC.

.. code-block:: bash

    docker run -it --name myiEBE chunshen1987/iebe-music:osg-dev

3. To delete all the Docker images in your laptop

.. code-block:: bash

    docker system prune -a
