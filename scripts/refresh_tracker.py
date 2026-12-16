"""Render the GitHub activity snapshot in a local clone of the fisheries wiki."""

import argparse
from datetime import datetime, timezone
import html
import json
from pathlib import Path
import re
import subprocess
from tempfile import NamedTemporaryFile
from urllib.parse import quote


PROJECTS = ("sdmRust", "RuSSt", "pRUStAM", "rustan")
FIELDS = """
  name url
  defaultBranchRef { name target { ... on Commit {
    history(first: 3) { nodes { committedDate messageHeadline url abbreviatedOid } }
  } } }
  issues(states: OPEN) { totalCount }
  pullRequests(states: OPEN) { totalCount }
  latestRelease { tagName url }
"""


def label(value):
    # GitHub commit and release names appear as plain text in Markdown tables.
    return re.sub(r"([\\`*_{}\[\]()|~])", r"\\\1", html.escape(value))


def get_activity():
    projects = [
        f'{name}: repository(owner: "jimianelli", name: "{name}") {{ {FIELDS} }}'
        for name in PROJECTS
    ]
    query = "{ " + "\n".join(projects) + " }"
    result = subprocess.run(
        ["gh", "api", "graphql", "-f", "query=" + query],
        check=True, stdout=subprocess.PIPE, text=True,
    )
    response = json.loads(result.stdout)
    if response.get("errors"):
        raise RuntimeError(response["errors"])
    return [response["data"][name] for name in PROJECTS]


def render(projects, date):
    lines = [
        f"GitHub activity checked **{date} UTC**. Counts and commit titles below are a snapshot. "
        "Open any activity link for the latest changes.",
        "", "| Project | Latest default-branch commit | Open issues | Open pull requests | Latest GitHub release |",
        "|---|---|---:|---:|---|",
    ]
    history = []
    for project in projects:
        name = project["name"]
        url = project["url"]
        branch = project["defaultBranchRef"]
        branch_url = url + "/commits/" + quote(branch["name"], safe="") + "/"
        commits = branch["target"]["history"]["nodes"]
        latest = commits[0]
        release = project["latestRelease"]
        release_link = (f"[{label(release['tagName'])}]({release['url']})"
                        if release else f"[None published]({url}/releases)")
        lines.append(
            f"| [{name}](https://github.com/jimianelli/fisheries-rust/wiki/{name}) "
            f"| [{latest['committedDate'][:10]} · {latest['abbreviatedOid']}]({latest['url']}) "
            f"| [{project['issues']['totalCount']}]({url}/issues) "
            f"| [{project['pullRequests']['totalCount']}]({url}/pulls) | {release_link} |"
        )
        history.extend(["", f"### {name}", ""])
        for commit in commits:
            history.append(f"- {commit['committedDate'][:10]} · "
                           f"[{label(commit['messageHeadline'])}]({commit['url']})")
        history.extend(["", f"[All {name} commits]({branch_url})"])
    lines.extend(["", "## Recent changes", *history, "",
                  "For reviewed scientific results, open a project page in the table. "
                  "Each includes a link to code changes since that review.",
                  "", "[How to refresh this snapshot](https://github.com/jimianelli/fisheries-rust#refresh-the-development-tracker)"])
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wiki", type=Path, help="local wiki clone containing Home.md")
    wiki = parser.parse_args().wiki
    if not (wiki / "Home.md").is_file():
        parser.error("Choose the local wiki clone containing Home.md")
    content = render(get_activity(), datetime.now(timezone.utc).date().isoformat())
    target = wiki / "Development-tracker.md"
    with NamedTemporaryFile("w", dir=wiki, delete=False, encoding="utf-8") as tmp:
        tmp.write(content)
    Path(tmp.name).replace(target)
    print(f"Refreshed {target}")


if __name__ == "__main__":
    main()
