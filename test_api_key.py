# this tests if your api keys work

import os
from dotenv import load_dotenv
from anthropic import Anthropic

# import the api from your .env file
load_dotenv()

# setup client using the api key and the base url. If used anthropic's api, sdk can automatically
# read if from the .env file, so you can only do "client = Anthropic()"
client = Anthropic(
    api_key=os.environ["NASA_CHAT_API_KEY"],
    base_url="https://api.asksage.ai.nasa.gov/server/anthropic")

# list available models
for m in client.models.list():
    print(m.id)

# get llm response object that has msg_id,  model_name, response block, token used etc
response = client.messages.create(
    model="claude-haiku-5-5", max_tokens=100,
    messages=[{"role": "user", "content": "what does NASA do? answer in one short sentence"}])

print(response)
print(response.content[0].text)

# response.content[0].text only works for simple text response, 
# for more complex responses, you can use the following code to get the text from the
#  response object
my_dict = {"question": "What's the annual budget of NASA", "instruction": "Be precise"}

response = client.messages.create(
    model="claude-haiku-5-5", max_tokens=1000,
    messages=[{"role": "user", "content": f"""{my_dict["question"]} {my_dict["instruction"]}"""}]
    )
text = "".join(b.text for b in response.content if b.type == "text")
print(text)

# Even this might not work for cases where agents use tools
