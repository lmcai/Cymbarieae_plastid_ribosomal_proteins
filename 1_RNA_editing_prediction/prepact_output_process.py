from bs4 import BeautifulSoup
import pandas as pd
import re

# Load the HTML file
with open("PREPACT3 - Request 39072.html", "r", encoding="utf-8") as f:
    soup = BeautifulSoup(f, "lxml")

# Find the Commons tab
commons_tab = soup.find("div", {"id": "commonstab"})
if not commons_tab:
    raise Exception("Commons tab not found.")

# Find all gene sections (each starts with <h2>Gene name: X)
gene_sections = commons_tab.find_all("h2")

# Iterate through each gene block
for gene_header in gene_sections:
    gene_name_match = re.search(r"Gene name: (.+)", gene_header.text.strip())
    if not gene_name_match:
        continue
    gene_name = gene_name_match.group(1).strip()
    # Find the table that follows this header
    table = gene_header.find_next("table", class_="listtblhead")
    if not table:
        print(f"Skipping {gene_name}: no table found.")
        continue
    # Parse headers
    headers = [th.get_text(strip=True) for th in table.find_all("th")]
    # Parse rows
    rows = []
    for tr in table.find_all("tr")[1:]:
        cells = [td.get_text(strip=True).replace('\xa0', ' ') for td in tr.find_all("td")]
        if cells:
            rows.append(cells)
    # Create DataFrame and save
    df = pd.DataFrame(rows, columns=headers)
    safe_name = re.sub(r'[^\w\-_\. ]', '_', gene_name)  # sanitize for filename
    output_file = f"{safe_name}_commons.csv"
    df.to_csv(output_file, index=False)
    print(f"Saved: {output_file}")
