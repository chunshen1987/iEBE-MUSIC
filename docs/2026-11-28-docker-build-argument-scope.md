# Docker build argument scope

The Docker publish workflows pass `IEBE_MUSIC_REF=${{ github.ref_name }}` to each matrix variant. Each Dockerfile declares `ARG IEBE_MUSIC_REF` in its build stage and uses the supplied value in `git clone --branch`. Local builds pass a branch or tag explicitly. [Branch publish workflow](../.github/workflows/docker-publish.yml#L47) · [Tag publish workflow](../.github/workflows/docker-publish-tags.yml#L47) · [Ubuntu Dockerfile](../docker/Dockerfile_ubuntu#L37) · [Dockerfile ARG reference](https://docs.docker.com/reference/dockerfile/#arg)

Checked the declarations and build argument usage in all four Dockerfiles, both publish workflows, and the local build examples. Validation was static because no container engine was available.
