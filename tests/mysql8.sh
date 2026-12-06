#!/usr/bin/env bash
# Import both schemas into a fresh, local-only MySQL 8 instance.
# For an unpacked server, set MYSQL_BASE to its prefix and put its tools on PATH.
set -euo pipefail
pasa=$(realpath -e "${1:?usage: mysql8.sh PASA_HOME}")
work=$(mktemp -d)
server_pid=
cleanup() {
    if [[ -n "$server_pid" ]]; then
        kill "$server_pid" 2>/dev/null || true
        wait "$server_pid" 2>/dev/null || true
    fi
    rm -rf -- "$work"
}
trap cleanup EXIT
server=(mysqld --no-defaults --datadir="$work/data" --socket="$work/mysql.sock"
        --pid-file="$work/server.pid" --skip-networking --mysqlx=0 --skip-log-bin
        --secure-file-priv=NULL --log-error="$work/server.log"
        --innodb-flush-log-at-trx-commit=2)
if [[ -n ${MYSQL_BASE:-} ]]; then
    server+=(--basedir="$MYSQL_BASE" --lc-messages-dir="$MYSQL_BASE/share/mysql")
fi
if ! "${server[@]}" --initialize-insecure; then cat "$work/server.log" >&2; exit 1; fi
"${server[@]}" &
server_pid=$!
client=(mysql --no-defaults --protocol=SOCKET --socket="$work/mysql.sock" -uroot -N -B)
for ((n=0; n<120; n++)); do
    if "${client[@]}" -e 'SELECT 1' >/dev/null 2>&1; then break; fi
    if ! kill -0 "$server_pid" 2>/dev/null; then cat "$work/server.log" >&2; exit 1; fi
    sleep 1
done
"${client[@]}" -e 'SELECT VERSION(), @@default_storage_engine, @@sql_mode'
"${client[@]}" -e 'CREATE DATABASE align_test CHARACTER SET utf8mb4; CREATE DATABASE admin_test CHARACTER SET utf8mb4'
"${client[@]}" align_test < "$pasa/schema/cdna_alignment_mysqlschema"
"${client[@]}" admin_test < "$pasa/schema/PASA2_admin.schema"
count() { "${client[@]}" -e "$1"; }
prefixes=$(count "SELECT COUNT(*) FROM information_schema.statistics WHERE table_schema='align_test' AND column_name IN ('gene_id','model_id') AND sub_part=255")
engines=$(count "SELECT COUNT(*) FROM information_schema.tables WHERE table_schema='admin_test' AND engine='MyISAM'")
[[ "$prefixes" = 6 && "$engines" = 4 ]]
"${client[@]}" align_test -e "INSERT INTO annotation_link (gene_id) VALUES (CONCAT(REPEAT('a',2999),'x')), (CONCAT(REPEAT('a',2999),'y'))"
matches=$(count "SELECT COUNT(*), MAX(CHAR_LENGTH(gene_id)) FROM align_test.annotation_link WHERE gene_id=CONCAT(REPEAT('a',2999),'y')")
[[ "$matches" = $'1\t3000' ]]
echo "Passed both schema imports, six 255-character index prefixes, four MyISAM tables, and exact lookup of a 3,000-character ID."
