#!/usr/bin/env bash
# test one image reference. Usage: .gitea/test.sh <image-ref>
set -euo pipefail

ref="${1:?usage: $0 <image-ref>}"
name="test-$$"
# the image ships without data: a small synthetic dataset is written by the repo's
# test/make_test_data.py into a volume (not a bind mount, as the runner's paths may not
# be visible to the daemon)
volume="methylmap-test-data-$$"
builder="methylmap-test-build-$$"
# curl runs in its own container inside the app container's network
curl_image="${CURL_IMAGE:-curlimages/curl:latest}"

docker pull -q "$curl_image" >/dev/null

cleanup() {
  docker rm -f "$name" "$builder" >/dev/null 2>&1 || true
  docker volume rm -f "$volume" >/dev/null 2>&1 || true
}
trap cleanup EXIT

[ "$(docker inspect -f '{{.Config.User}}' "$ref")" = "app" ] \
  || { echo "image does not default to the app user" >&2; exit 1; }

in_app_net() { docker run --rm --network "container:$name" "$curl_image" "$@"; }

# write the test data with the image's own python (it has pysam and numpy).
# runs as root only because the fresh volume is root-owned; the app itself runs as "app"
docker volume create "$volume" >/dev/null
docker create --name "$builder" --user 0 -v "$volume:/data" "$ref" \
  python /tmp/make_test_data.py /data >/dev/null
docker cp test/make_test_data.py "$builder:/tmp/make_test_data.py"
docker start -a "$builder" >/dev/null 2>&1 \
  || { docker logs "$builder" | tail -50; echo "writing the test data failed" >&2; exit 1; }
docker rm -f "$builder" >/dev/null

# test with similar environment as app servers run it
run_app() {
  docker run -d --name "$name" -v "$volume:/data:ro" \
    --read-only --tmpfs /tmp:rw,noexec,nosuid,size=256m \
    --cap-drop ALL --security-opt no-new-privileges \
    -e GUNICORN_CMD_ARGS=--no-control-socket \
    "$@" "$ref" >/dev/null
}

# grep the page title too, so an error page served with a 200 does not pass
wait_for() {
  for _ in $(seq 1 30); do
    in_app_net -fsS "$1" 2>/dev/null | grep -qF "<title>methylmap</title>" && return 0
    sleep 2
  done
  docker logs "$name" || true
  echo "app did not answer at $1" >&2
  return 1
}

content_type() { in_app_net -fsS -o /dev/null -w '%{content_type}' "$1"; }

run_app
wait_for http://127.0.0.1:8080/
case "$(content_type http://127.0.0.1:8080/_dash-layout)" in
  application/json*) ;;
  *) echo "dash layout not served" >&2; exit 1 ;;
esac
docker rm -f "$name" >/dev/null

# APP_BASE_PATH should move where the app answers, not break it
run_app -e APP_BASE_PATH=/sub
wait_for http://127.0.0.1:8080/sub/
# Dash serves its index page for any unknown path, so a 200 proves nothing here:
# check that the API and assets answer with their own content types under the prefix
case "$(content_type http://127.0.0.1:8080/sub/_dash-layout)" in
  application/json*) ;;
  *) echo "dash routes not served under /sub/" >&2; exit 1 ;;
esac
case "$(content_type http://127.0.0.1:8080/sub/assets/1000Genomes_GNAS.png)" in
  image/png*) ;;
  *) echo "assets not served under /sub/" >&2; exit 1 ;;
esac
docker rm -f "$name" >/dev/null

echo "test passed"
