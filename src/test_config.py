import yaml

with open("config/config.yaml", "r") as f:
    config = yaml.safe_load(f)

print(config["project"])
print(config["tcga"]["project_id"])
