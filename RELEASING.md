# Making a PASA release

Branches: fixes are committed to `devel`. `master` changes only at a release, so it always equals the latest
official release. Tags are `pasa-vX.Y.Z`.

A release has three assets:
1. the GitHub release `pasa-vX.Y.Z`, with release notes taken from `Changelog.txt`;
2. `PASApipeline.vX.Y.Z.FULL.tar.gz` attached to that release (source plus all submodules, which a plain
   GitHub source archive leaves out);
3. the Docker images `pasapipeline/pasapipeline:X.Y.Z` and `:latest` on Docker Hub.

Singularity/Apptainer images are not published. Users can build one from the Docker image
(`Docker/make_simg.sh`, or `apptainer build pasa.sif docker://pasapipeline/pasapipeline:X.Y.Z`).

## Steps

Below, `X.Y.Z` is the new version.

1. **Test on devel.** Run the sample pipeline (`sample_data/runMe.SQLite.sh`) and the tests in `tests/`
   (`perl tests/gff3_phase_roundtrip.t`, and any others).

2. **Release commit on devel.** In one commit titled `release vX.Y.Z`:
   - `Changelog.txt`: rename the `## devel (next release)` heading to `## PASA release vX.Y.Z <Mon D, YYYY>`;
   - `Launch_PASA_pipeline.pl`: `my $VERSION = "X.Y.Z";`
   - `Docker/VERSION.txt`: `X.Y.Z`.

3. **Docker commit on devel.** In a second commit titled `docker update for release vX.Y.Z`, set
   `Docker/Dockerfile` to build that release commit:
   ```
   ## pasapipeline vX.Y.Z
   ENV PASA_CO <full hash of the release commit>
   ```

4. **Push and tag.** Push devel, fast-forward master to it, and tag the Docker commit:
   ```
   git push origin devel
   git push origin devel:master
   git tag pasa-vX.Y.Z && git push origin pasa-vX.Y.Z
   ```

5. **FULL tarball.** `release_tools/make_full_tarball.sh X.Y.Z /tmp/pasa_release`. It clones the tag
   recursively, removes the `.git` directories and writes `PASApipeline.vX.Y.Z.FULL.tar.gz`.

6. **GitHub release.** Use this section of `Changelog.txt` as the notes (Markdown: link issues as `#N` and
   people as `@login`), ending with the line
   `** Download the FULL version containing all required submodules **`:
   ```
   gh release create pasa-vX.Y.Z /tmp/pasa_release/PASApipeline.vX.Y.Z.FULL.tar.gz \
       -R PASApipeline/PASApipeline --title "PASA Release vX.Y.Z" --notes-file notes.md
   ```

7. **Docker image.** On a host with Docker and a Docker Hub login for the `pasapipeline` organization:
   ```
   cd Docker
   docker build -t pasapipeline/pasapipeline:X.Y.Z .
   docker tag pasapipeline/pasapipeline:X.Y.Z pasapipeline/pasapipeline:latest
   ```
   The image clones `PASA_CO` from GitHub, so steps 3 and 4 must be pushed first. Before pushing, check the
   image's version and run the sample data inside it:
   ```
   docker run --rm pasapipeline/pasapipeline:X.Y.Z bash -c \
     'cd $PASAHOME && git log --oneline -1 && cp -r $PASAHOME /tmp/P && cd /tmp/P/sample_data && ./runMe.SQLite.sh'
   ```
   Then push both tags (or run `Docker/push_docker.sh`):
   ```
   docker push pasapipeline/pasapipeline:X.Y.Z
   docker push pasapipeline/pasapipeline:latest
   ```

8. **After the release.** Comment on and close the issues fixed in this release. Open a new
   `## devel (next release)` section at the top of `Changelog.txt` on devel for the next round of fixes.
