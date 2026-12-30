"""Small Mithril Compute API client; the API key is read only from a file."""

from __future__ import annotations

import argparse
import json
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path


BASE = "https://api.mithril.ai/v2"


def request(key_path: Path, method: str, path: str, *, params=None, body=None):
    key = key_path.read_text().strip()
    if not key.startswith("fkey_"):
        raise ValueError("Mithril key file does not contain an fkey_ API key")
    url = BASE + path
    if params:
        url += "?" + urllib.parse.urlencode(params)
    payload = json.dumps(body).encode() if body is not None else None
    req = urllib.request.Request(url, data=payload, method=method,
                                 headers={"Authorization": f"Bearer {key}",
                                          "Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=30) as response:
            data = response.read()
            return json.loads(data) if data else None
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode(errors="replace")[:500]
        raise RuntimeError(f"Mithril API HTTP {exc.code}: {detail}") from None
    except urllib.error.URLError as exc:
        raise RuntimeError(f"Cannot reach Mithril API: {exc.reason}") from None


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--key-file", type=Path, default=Path("mithril.api-key"))
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("projects")
    sub.add_parser("instance-types")
    sub.add_parser("availability")
    keys = sub.add_parser("ssh-keys")
    keys.add_argument("--project", required=True)
    register = sub.add_parser("register-ssh-key")
    register.add_argument("--project", required=True)
    register.add_argument("--name", required=True)
    register.add_argument("--public-key-file", type=Path, required=True)
    launch = sub.add_parser("launch")
    launch.add_argument("--project", required=True)
    launch.add_argument("--region", required=True)
    launch.add_argument("--instance-type", required=True)
    launch.add_argument("--limit-price", required=True, help="Maximum USD/hour, e.g. '$15.50'")
    launch.add_argument("--ssh-key-fid", required=True)
    launch.add_argument("--name", default="alphagenome-k562-cis-eval")
    launch.add_argument("--dry-run", action="store_true")
    instances = sub.add_parser("instances")
    instances.add_argument("--project", required=True)
    bids = sub.add_parser("bids")
    bids.add_argument("--project", required=True)
    bid_status = sub.add_parser("bid-status")
    bid_status.add_argument("bid_fid")
    instance_status = sub.add_parser("instance-status")
    instance_status.add_argument("instance_fid")
    cancel = sub.add_parser("cancel-bid")
    cancel.add_argument("bid_fid")
    args = parser.parse_args()
    if args.command == "projects":
        result = request(args.key_file, "GET", "/projects")
    elif args.command == "instance-types":
        result = request(args.key_file, "GET", "/instance-types")
    elif args.command == "availability":
        result = request(args.key_file, "GET", "/spot/availability")
    elif args.command == "ssh-keys":
        result = request(args.key_file, "GET", "/ssh-keys", params={"project": args.project})
    elif args.command == "register-ssh-key":
        result = request(args.key_file, "POST", "/ssh-keys",
                         body={"project": args.project, "name": args.name,
                               "public_key": args.public_key_file.read_text().strip()})
        result.pop("private_key", None)
    elif args.command == "launch":
        if not args.limit_price.startswith("$"):
            parser.error("--limit-price must include a leading '$'")
        payload = {"project": args.project, "region": args.region,
                   "instance_type": args.instance_type, "limit_price": args.limit_price,
                   "instance_quantity": 1, "name": args.name,
                   "launch_specification": {"volumes": [], "ssh_keys": [args.ssh_key_fid]}}
        result = payload if args.dry_run else request(args.key_file, "POST", "/spot/bids", body=payload)
    elif args.command == "instances":
        result = request(args.key_file, "GET", "/instances", params={"project": args.project})
    elif args.command == "bids":
        result = request(args.key_file, "GET", "/spot/bids", params={"project": args.project})
    elif args.command == "bid-status":
        result = request(args.key_file, "GET", f"/spot/bids/{args.bid_fid}/status")
    elif args.command == "instance-status":
        result = request(args.key_file, "GET", f"/instances/{args.instance_fid}/status")
    else:
        result = request(args.key_file, "DELETE", f"/spot/bids/{args.bid_fid}")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
